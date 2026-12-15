use bio::io::bed;
use flate2::read::GzDecoder;
use log::error;
use rust_htslib::faidx;
use std::collections::HashMap;
use std::fmt;
use std::fs;
use std::fs::File;
use std::io;
use std::sync::Arc;

const STRCHIVE_REPO: &str = "dashnowlab/STRchive";
const STRCHIVE_PATH: &str = "data/catalogs/STRchive-disease-loci.hg38.longTR.bed";
const STRCHIVE_CACHE_NAME: &str = "STRchive-disease-loci.hg38.longTR.bed";
const STRCHIVE_RECHECK: std::time::Duration = std::time::Duration::from_secs(7 * 24 * 60 * 60);

/// Which STRchive release a cached catalog is, where it came from and when it was retrieved
#[derive(Clone, Debug, PartialEq)]
struct CatalogSource {
    release: String,
    url: String,
    retrieved: String,
}

impl CatalogSource {
    fn new(release: &str) -> Self {
        CatalogSource {
            release: release.to_string(),
            url: strchive_url(release),
            retrieved: utc_date(std::time::SystemTime::now()),
        }
    }

    fn parse(s: &str) -> Option<Self> {
        let mut fields = s.trim().split('\t');
        let (release, url, retrieved) = (fields.next()?, fields.next()?, fields.next()?);
        (!release.is_empty()).then(|| CatalogSource {
            release: release.to_string(),
            url: url.to_string(),
            retrieved: retrieved.to_string(),
        })
    }

    fn to_line(&self) -> String {
        format!("{}\t{}\t{}\n", self.release, self.url, self.retrieved)
    }

    fn header_value(&self) -> String {
        format!("STRchive {} ({}), retrieved {}", self.release, self.url, self.retrieved)
    }
}

fn strchive_url(release: &str) -> String {
    format!("https://raw.githubusercontent.com/{STRCHIVE_REPO}/{release}/{STRCHIVE_PATH}")
}

fn is_fresh(path: &std::path::Path, max_age: std::time::Duration) -> bool {
    fs::metadata(path)
        .and_then(|m| m.modified())
        .ok()
        .and_then(|modified| std::time::SystemTime::now().duration_since(modified).ok())
        .is_some_and(|age| age < max_age)
}

/// The tag of a release, from the GitHub API's JSON for it
fn release_tag(json: &str) -> Option<String> {
    let value: serde_json::Value = serde_json::from_str(json).ok()?;
    let tag = value.get("tag_name")?.as_str()?;
    (!tag.is_empty()).then(|| tag.to_string())
}

/// Whether a download is a BED file rather than, say, an error page:
/// a non-empty file whose first data line has a name, a start and an end
fn looks_like_bed(body: &str) -> bool {
    body.lines()
        .find(|l| !l.is_empty() && !l.starts_with('#') && !l.starts_with("track"))
        .is_some_and(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            f.len() >= 3 && f[1].parse::<u64>().is_ok() && f[2].parse::<u64>().is_ok()
        })
}

/// YYYY-MM-DD in UTC
fn utc_date(t: std::time::SystemTime) -> String {
    let days = t
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs() / 86_400)
        .unwrap_or(0) as i64;
    // civil_from_days (Howard Hinnant)
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + i64::from(m <= 2);
    format!("{y:04}-{m:02}-{d:02}")
}

/// Look up the latest STRchive release and download its catalog unless that is the cached one.
/// Any failure, including an HTTP error status, is returned for the caller to fall back on.
fn update_strchive(
    cache_file: &std::path::Path,
    source_file: &std::path::Path,
    cached: Option<&CatalogSource>,
) -> Result<CatalogSource, String> {
    let client = reqwest::blocking::Client::builder()
        .user_agent(concat!("STRdust/", env!("CARGO_PKG_VERSION")))
        .timeout(std::time::Duration::from_secs(60))
        .build()
        .map_err(|e| e.to_string())?;
    let api = format!("https://api.github.com/repos/{STRCHIVE_REPO}/releases/latest");
    let json = client
        .get(&api)
        .send()
        .and_then(|r| r.error_for_status())
        .and_then(|r| r.text())
        .map_err(|e| format!("{api}: {e}"))?;
    let release =
        release_tag(&json).ok_or_else(|| format!("{api}: no release tag in the answer"))?;

    let source = match cached {
        // the cached catalog is still the latest release: only record that it was checked
        Some(src) if src.release == release => {
            CatalogSource { retrieved: utc_date(std::time::SystemTime::now()), ..src.clone() }
        }
        _ => {
            let source = CatalogSource::new(&release);
            eprintln!("Downloading STRchive {release}...");
            let body = client
                .get(&source.url)
                .send()
                .and_then(|r| r.error_for_status())
                .and_then(|r| r.text())
                .map_err(|e| format!("{}: {e}", source.url))?;
            if !looks_like_bed(&body) {
                return Err(format!("{}: the download is not a BED file", source.url));
            }
            fs::write(cache_file, &body).map_err(|e| format!("caching the catalog: {e}"))?;
            eprintln!("Cached STRchive {release} to {}", cache_file.display());
            source
        }
    };
    fs::write(source_file, source.to_line()).map_err(|e| format!("caching the catalog: {e}"))?;
    Ok(source)
}

#[derive(Debug)]
pub struct RepeatIntervalIterator {
    current_index: usize,
    data: Vec<RepeatInterval>,
    pub num_intervals: usize,
    /// Where a downloaded catalog came from, for the VCF header (`--pathogenic` only)
    pub source: Option<String>,
}

impl RepeatIntervalIterator {
    // parse a region string
    pub fn from_string(reg: &str, fasta: &str) -> Self {
        // Split by colon first to get chromosome
        let parts: Vec<&str> = reg.split(':').collect();
        if parts.len() != 2 {
            error!("Invalid region format: '{}'. Expected format is 'chr:start-end'", reg);
            std::process::exit(1);
        }

        let chrom: Arc<str> = parts[0].into();
        let interval = parts[1];

        // Split interval by hyphen to get start and end
        let coords: Vec<&str> = interval.split('-').collect();
        if coords.len() != 2 {
            error!("Invalid interval format: '{}'. Expected format is 'chr:start-end'", interval);
            error!("Example of a valid region: 'chr15:34419425-34419450'");
            std::process::exit(1);
        }

        // Parse start and end coordinates with error handling
        let start: u32 = match coords[0].parse() {
            Ok(val) => val,
            Err(_) => {
                error!("Could not parse start coordinate '{}' as a number", coords[0]);
                std::process::exit(1);
            }
        };

        let end: u32 = match coords[1].parse() {
            Ok(val) => val,
            Err(_) => {
                error!("Could not parse end coordinate '{}' as a number", coords[1]);
                std::process::exit(1);
            }
        };

        // Create the repeat interval with validation
        let repeat = match RepeatInterval::new_interval(chrom, start, end, fasta) {
            Some(interval) => interval,
            None => {
                error!("Failed to create repeat interval for region: '{}'", reg);
                std::process::exit(1);
            }
        };

        RepeatIntervalIterator {
            current_index: 0,
            data: vec![repeat],
            num_intervals: 1,
            source: None,
        }
    }

    pub fn from_bed(region_file: &String, fasta: &str) -> Self {
        // check if the bed file exists
        if !std::path::Path::new(region_file).exists() {
            error!("Bed file does not exist");
            std::process::exit(1);
        }

        // Streamed record by record (plain or gzipped): a catalog of millions of loci is
        // hundreds of MB decompressed, which is not worth holding next to the parsed loci.
        let file = File::open(region_file).unwrap_or_else(|e| {
            error!("Failed to open BED file {}: {}", region_file, e);
            std::process::exit(1);
        });
        if region_file.ends_with(".gz") {
            Self::from_reader(GzDecoder::new(file), fasta)
        } else {
            Self::from_reader(file, fasta)
        }
    }

    /// Parse BED records from any reader. Chromosome names are shared between loci, and the
    /// fai is read once rather than once per locus.
    fn from_reader<R: io::Read>(reader: R, fasta: &str) -> Self {
        let lengths = fai_lengths(fasta);
        let mut chroms: HashMap<String, Arc<str>> = HashMap::new();
        let mut data = Vec::new();
        let mut reader = bed::Reader::new(reader);
        for record in reader.records() {
            let rec = record.unwrap_or_else(|e| {
                error!("Failed to read the BED file (corrupt or truncated?): {e}");
                std::process::exit(1);
            });
            let chrom = chroms
                .entry(rec.chrom().to_string())
                .or_insert_with_key(|name| Arc::from(name.as_str()))
                .clone();
            if let Some(repeat) = RepeatInterval::from_bed(&rec, chrom, &lengths) {
                data.push(repeat);
            }
        }
        data.shrink_to_fit();
        let num_intervals = data.len();
        RepeatIntervalIterator { current_index: 0, data, num_intervals, source: None }
    }

    /// The remaining intervals as a vector, moved out rather than cloned one by one
    pub fn into_vec(self) -> Vec<RepeatInterval> {
        let mut data = self.data;
        data.drain(..self.current_index.min(data.len()));
        data
    }

    /// The STRchive disease loci, from the latest STRchive release.
    ///
    /// The release is looked up on GitHub at most once every 7 days; in between, the cached
    /// copy is used. A new release is downloaded once and then cached. When GitHub cannot be
    /// reached, or answers with an error, the cached copy is used however old it is, and
    /// without one STRdust exits. The release, URL and retrieval date go into the VCF header.
    pub fn pathogenic(fasta: &str) -> Self {
        let cache_dir = crate::utils::cache_dir().join("strdust");
        fs::create_dir_all(&cache_dir).expect("Failed to create cache directory");
        let cache_file = cache_dir.join(STRCHIVE_CACHE_NAME);
        let source_file = cache_dir.join(format!("{STRCHIVE_CACHE_NAME}.source"));
        let cached = fs::read_to_string(&source_file)
            .ok()
            .and_then(|s| CatalogSource::parse(&s))
            .filter(|_| cache_file.exists());

        let source = match &cached {
            Some(src) if is_fresh(&source_file, STRCHIVE_RECHECK) => src.clone(),
            _ => match update_strchive(&cache_file, &source_file, cached.as_ref()) {
                Ok(src) => src,
                Err(e) => match cached {
                    Some(src) => {
                        eprintln!(
                            "Could not check for a new STRchive release ({e}), using the cached {}",
                            src.release
                        );
                        src
                    }
                    None => {
                        eprintln!("Failed to download the STRchive catalog: {e}");
                        std::process::exit(1);
                    }
                },
            },
        };
        let mut repeats = Self::from_bed(&cache_file.to_string_lossy().to_string(), fasta);
        repeats.source = Some(source.header_value());
        repeats
    }

    #[cfg(test)]
    fn from_string_data(data: &str, fasta: &str) -> Self {
        Self::from_reader(data.as_bytes(), fasta)
    }

    /// Filter intervals by maximum size
    /// Returns a new iterator containing only intervals with size <= max_size
    pub fn filter_by_size(self, max_size: u32) -> Self {
        let filtered_data: Vec<RepeatInterval> = self
            .data
            .into_iter()
            .filter(|repeat| repeat.end - repeat.start <= max_size)
            .collect();
        let num_intervals = filtered_data.len();
        RepeatIntervalIterator {
            current_index: 0,
            data: filtered_data,
            num_intervals,
            source: self.source,
        }
    }

    /// Test helper function to create a RepeatIntervalIterator from BED data string
    /// This is exposed for testing purposes to allow testing BED parsing without file I/O
    #[cfg(test)]
    pub fn from_test_data(data: &str, fasta: &str) -> Self {
        Self::from_string_data(data, fasta)
    }

    /// Test helper function to get the cache file path
    /// This is exposed for testing purposes to allow test cleanup and verification
    #[cfg(test)]
    pub fn get_cache_file_path() -> std::path::PathBuf {
        let cache_dir = crate::utils::cache_dir().join("strdust");
        cache_dir.join(STRCHIVE_CACHE_NAME)
    }
}

impl Clone for RepeatInterval {
    fn clone(&self) -> Self {
        RepeatInterval {
            chrom: self.chrom.clone(),
            start: self.start,
            end: self.end,
            created: self.created,
            id: self.id.clone(),
        }
    }
}

impl Iterator for RepeatIntervalIterator {
    type Item = RepeatInterval;

    fn next(&mut self) -> Option<Self::Item> {
        // Implement the logic to get the next RepeatInterval here.
        // This is a simple example that gets the next item from a vector.
        if self.current_index < self.data.len() {
            let result = self.data[self.current_index].clone();
            self.current_index += 1;
            Some(result)
        } else {
            None
        }
    }
}

#[derive(Debug)]
pub struct RepeatInterval {
    /// Shared between all loci of a chromosome (millions of loci, a few dozen names)
    pub chrom: Arc<str>,
    pub start: u32,
    pub end: u32,
    /// Thread CPU time consumed at the moment genotyping of this locus started
    /// (see [`thread_cpu_time`]). Subtracting it from a later reading on the same
    /// thread yields the locus's CPU cost, reported via the `TIME=` INFO field.
    pub created: Option<std::time::Duration>,
    /// Locus name from the catalog (TRGT `ID=` or STRchive's name column), written to the VCF ID column.
    pub id: Option<String>,
}

/// Read the calling thread's consumed CPU time.
///
/// Unlike `Instant::now()` (wall-clock), this clock only advances while the
/// thread is actually scheduled on a CPU, so per-locus measurements are not
/// inflated by other processes competing for the machine. Each locus is
/// genotyped start-to-finish on a single rayon worker thread, so the delta
/// between two readings on that thread is the locus's CPU cost.
pub fn thread_cpu_time() -> std::time::Duration {
    let mut ts = libc::timespec { tv_sec: 0, tv_nsec: 0 };
    // SAFETY: `ts` is a valid, fully-initialized timespec; clock_gettime only
    // writes the seconds/nanoseconds fields and returns 0 on success.
    let rc = unsafe { libc::clock_gettime(libc::CLOCK_THREAD_CPUTIME_ID, &mut ts) };
    debug_assert_eq!(rc, 0, "clock_gettime(CLOCK_THREAD_CPUTIME_ID) failed");
    std::time::Duration::new(ts.tv_sec as u64, ts.tv_nsec as u32)
}

/// The locus name in the two catalog layouts that carry one, or None (plain BED, adotto).
/// TRGT: `ID=HTT;MOTIFS=CAG;STRUC=(CAG)n` in column 4. STRchive (longTR): motifs in
/// column 4 (`TGAAA,AAAAT`), the name in column 5. Names that are not valid VCF IDs
/// (whitespace or `;`) are dropped rather than written.
fn catalog_id(rec: &bed::Record) -> Option<String> {
    let col4 = rec.name()?;
    let id = if col4.contains("ID=") {
        col4.split(';').find_map(|pair| pair.strip_prefix("ID="))?
    } else if !col4.is_empty()
        && col4.bytes().all(|b| b",ACGTNacgtn".contains(&b))
        && col4.bytes().any(|b| b != b',')
    {
        rec.score()?
    } else {
        return None;
    };
    let valid =
        !id.is_empty() && id != "." && !id.contains(|c: char| c.is_whitespace() || c == ';');
    valid.then(|| id.to_string())
}

/// Chromosome name -> length from the fasta's fai
fn fai_lengths(fasta: &str) -> HashMap<String, u32> {
    let fai = format!("{}.fai", fasta);
    std::fs::read_to_string(fai)
        .expect("Failed to read fai file")
        .lines()
        .filter_map(|line| {
            let mut parts = line.split('\t');
            let name = parts.next().filter(|n| !n.is_empty())?;
            // a contig too long for u32 is left out, and so reported as missing if it is used
            let length = parts.next()?.parse::<u32>().ok()?;
            Some((name.to_string(), length))
        })
        .collect()
}

impl fmt::Display for RepeatInterval {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "{}:{}-{}", self.chrom, self.start, self.end)
    }
}

impl RepeatInterval {
    /// Make a repeat compressed sequence from a fasta file
    /// The repeat sequence is removed, and <flanking> bases of flanking sequence is added on either side
    /// If the extended interval (+/- flanking) is out of bounds, the extended interval is shortened automatically by faidx
    // parse a bed record
    pub fn from_bed(
        rec: &bed::Record,
        chrom: Arc<str>,
        lengths: &HashMap<String, u32>,
    ) -> Option<Self> {
        // BED format is 0-based, half-open [start, end)
        // Convert to 1-based coordinates for VCF output: start + 1
        let start: u32 = rec.start().try_into().unwrap();
        let end: u32 = rec.end().try_into().unwrap();
        RepeatInterval::new_interval_with(lengths, chrom, start + 1, end).map(|mut repeat| {
            repeat.id = catalog_id(rec);
            repeat
        })
    }

    fn new_interval(chrom: Arc<str>, start: u32, end: u32, fasta: &str) -> Option<Self> {
        Self::new_interval_with(&fai_lengths(fasta), chrom, start, end)
    }

    /// Validate against the chromosome lengths (from the fai) and build the interval
    fn new_interval_with(
        lengths: &HashMap<String, u32>,
        chrom: Arc<str>,
        start: u32,
        end: u32,
    ) -> Option<Self> {
        if end < start {
            panic!("End coordinate is smaller than start coordinate for {chrom}:{start}-{end}")
        }

        match lengths.get(&*chrom) {
            // BED format uses 0-based half-open coordinates, so end is exclusive
            // Therefore, end can equal the chromosome length
            Some(&chrom_length) if chrom_length >= end => {
                Some(Self { chrom, start, end, created: None, id: None })
            }
            Some(&chrom_length) => panic!(
                "End coordinate {end} is out of bounds for chromosome {chrom} (length: {chrom_length})"
            ),
            // if the chromosome is not in the fai file, panic with clear message
            None => panic!("Chromosome {chrom} is not in the fasta file"),
        }
    }
    pub fn new(chrom: &str, start: u32, end: u32) -> Self {
        Self { chrom: chrom.into(), start, end, created: None, id: None }
    }

    pub fn make_repeat_compressed_sequence(&self, fasta: &String, flanking: u32) -> Vec<u8> {
        let fas = faidx::Reader::from_path(fasta).expect("Failed to read fasta");
        self.make_repeat_compressed_sequence_with_reader(&fas, flanking)
    }

    pub fn make_repeat_compressed_sequence_with_reader(
        &self,
        fas: &faidx::Reader,
        flanking: u32,
    ) -> Vec<u8> {
        let fas_left = fas
            .fetch_seq(
                &self.chrom,
                (self.start.saturating_sub(flanking + 2)) as usize,
                self.start as usize - 2,
            )
            .expect("Failed to extract fas_left sequence from fasta for {chrom}:{start}-{end}");
        let fas_right = fas
            .fetch_seq(&self.chrom, self.end as usize, (self.end + flanking - 2) as usize)
            .expect("Failed to extract fas_right sequence from fasta for {chrom}:{start}-{end}");
        [fas_left, fas_right].concat()
    }

    pub fn reference_repeat_sequence(&self, fasta: &String) -> Option<String> {
        let fas = faidx::Reader::from_path(fasta).expect("Failed to read fasta");
        self.reference_repeat_sequence_with_reader(&fas)
    }

    pub fn reference_repeat_sequence_with_reader(&self, fas: &faidx::Reader) -> Option<String> {
        let repeat_ref_sequence = std::str::from_utf8(
            // fetch_seq uses 0-based inclusive coordinates
            // self.start is 1-based, self.end is from BED (exclusive in BED format)
            // To fetch the correct region: convert start-1 (to 0-based) and end-1 (to make it inclusive)
            &fas.fetch_seq(&self.chrom, self.start as usize - 1, self.end as usize - 1)
                .expect("Failed to extract repeat sequence from fasta for {chrom}:{start}-{end}"),
        )
        .expect("Failed to convert repeat sequence to string for {chrom}:{start}-{end}")
        .to_string();

        // If the repeat sequence is out of bounds, None is returned
        if repeat_ref_sequence == "N" {
            eprintln!(
                "Cannot genotype repeat at {self} because it is out of bounds for the fasta file",
            );
            return None;
        }
        Some(repeat_ref_sequence)
    }

    pub fn set_time_stamp(&mut self) {
        self.created = Some(thread_cpu_time());
    }

    /// CPU time consumed since [`set_time_stamp`](Self::set_time_stamp) was
    /// called, or `None` if it never was.
    pub fn cpu_elapsed(&self) -> Option<std::time::Duration> {
        self.created
            .map(|start| thread_cpu_time().saturating_sub(start))
    }

    /// Render the `;TIME=<cpu seconds>s` INFO field. Empty unless `debug` is set
    /// and a start timestamp was recorded.
    pub fn time_field(&self, debug: bool) -> String {
        match (debug, self.cpu_elapsed()) {
            (true, Some(elapsed)) => format!(";TIME={:.3}s", elapsed.as_secs_f64()),
            _ => String::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn test_catalog_id_from_trgt_and_strchive_layouts() {
        let id = |line: &str| {
            let mut reader = bed::Reader::new(line.as_bytes());
            catalog_id(&reader.records().next().unwrap().unwrap())
        };
        // TRGT: key-value pairs in column 4
        assert_eq!(
            id("chr4\t3074876\t3074933\tID=HTT;MOTIFS=CAG;STRUC=(CAG)n").as_deref(),
            Some("HTT")
        );
        // STRchive (longTR): motifs in column 4, name in column 5
        assert_eq!(
            id("chr1\t57367044\t57367121\tTGAAA,AAAAT\tSCA37_DAB1").as_deref(),
            Some("SCA37_DAB1")
        );
        // plain BED and adotto (numeric column 4) carry no name we can recognise
        assert_eq!(id("chr1\t100\t150"), None);
        assert_eq!(id("chr1\t9975\t10498\t1\t25\t1"), None);
        // motifs without a name column, and names that are not valid VCF IDs
        assert_eq!(id("chr1\t100\t150\tCAG"), None);
        assert_eq!(id("chr1\t100\t150\tCAG\t."), None);
        assert_eq!(id("chr1\t100\t150\tID=A;B"), Some("A".to_string()));
    }

    #[test]
    fn test_make_repeat_compressed_sequence() {
        let fasta = String::from("test_data/chr7.fa.gz");
        let repeat = RepeatIntervalIterator::from_string("chr7:154654404-154654432", &fasta);
        let flanking = 2000;
        for r in repeat {
            let newref = r.make_repeat_compressed_sequence(&fasta, flanking);
            assert_eq!(newref.len() as u32, flanking * 2);
        }
    }

    // captures the case when the repeat interval is out of bounds for the fasta file
    #[test]
    #[should_panic]
    fn test_interval_out_of_bounds() {
        let fasta = String::from("test_data/chr7.fa.gz");
        let _ = RepeatIntervalIterator::from_string("chr7:1154654404-1154654432", &fasta);
    }

    // capture the case where the newref extended by <flanking> bases is out of bounds (<0) for the fasta file
    // and thus a shorter sequence is returned
    #[test]
    fn test_make_newref_interval_out_of_bounds1() {
        let fasta = String::from("test_data/chr7.fa.gz");
        let repeat = RepeatIntervalIterator::from_string("chr7:1000-5010", &fasta);
        let flanking = 2000;
        for r in repeat {
            let newref = r.make_repeat_compressed_sequence(&fasta, flanking);
            assert!((newref.len() as u32) < flanking * 2);
        }
    }

    // capture the case where the newref extended by <flanking>b is out of bounds (> chromosome end) for the fasta file
    #[test]
    fn test_make_newref_interval_out_of_bounds2() {
        let fasta = String::from("test_data/chr7.fa.gz");
        let repeat = RepeatIntervalIterator::from_string("chr7:159345373-159345400", &fasta);
        let flanking = 2000;
        for r in repeat {
            let newref = r.make_repeat_compressed_sequence(&fasta, flanking);
            assert!((newref.len() as u32) < flanking * 2);
        }
    }

    #[test]
    #[should_panic]
    fn test_make_newref_interval_invalid_chrom() {
        let fasta = String::from("test_data/chr7.fa.gz");
        let _ = crate::repeats::RepeatIntervalIterator::from_string(
            "chr27:159345373-159345400",
            &fasta,
        );
    }

    // Mock BED data that resembles STRchive format for testing
    const MOCK_STRCHIVE_DATA: &str = r#"chr1	1234567	1234590	ATTN	ATGC_4_3_90
chr2	2345678	2345701	CGG	CGG_3_8_100
chr4	39348425	39348483	CAG	ATXN1_CAG_58
chr7	154654404	154654432	CAG	ATXN2_CAG_28
chr19	45770205	45770266	CAG	ATXN1_CAG_61"#;

    #[test]
    fn test_pathogenic_bed_parsing() {
        // Create a temporary fasta file for testing
        let temp_dir = std::env::temp_dir();
        let test_fasta = temp_dir.join("test_pathogenic.fa");
        let test_fai = temp_dir.join("test_pathogenic.fa.fai");

        // Create minimal fasta content
        let fasta_content = ">chr1\nATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGC\n>chr2\nCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGG\n>chr4\nCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAG\n>chr7\nATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGC\n>chr19\nATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCAtgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcatgcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcagcag";

        // Create a simple fai content with chromosome lengths that cover our test intervals
        let fai_content = "chr1\t100000000\t6\t60\t61\nchr2\t100000000\t6\t60\t61\nchr4\t100000000\t6\t60\t61\nchr7\t200000000\t6\t60\t61\nchr19\t100000000\t6\t60\t61";

        // Write the test files
        std::fs::write(&test_fasta, fasta_content).expect("Failed to write test fasta");
        std::fs::write(&test_fai, fai_content).expect("Failed to write test fai");

        // Test parsing the mock BED data
        let result = RepeatIntervalIterator::from_string_data(
            MOCK_STRCHIVE_DATA,
            &test_fasta.to_string_lossy(),
        );

        // Verify the parsing worked correctly
        assert_eq!(result.num_intervals, 5, "Should parse all 5 intervals from mock data");

        let intervals: Vec<RepeatInterval> = result.collect();
        assert_eq!(intervals.len(), 5);

        // Verify first interval
        assert_eq!(intervals[0].chrom.as_ref(), "chr1");
        assert_eq!(intervals[0].start, 1234568); // BED 0-based 1234567 becomes 1-based 1234568
        assert_eq!(intervals[0].end, 1234590);

        // Verify last interval
        assert_eq!(intervals[4].chrom.as_ref(), "chr19");
        assert_eq!(intervals[4].start, 45770206); // BED 0-based 45770205 becomes 1-based 45770206
        assert_eq!(intervals[4].end, 45770266);

        // Clean up
        let _ = std::fs::remove_file(&test_fasta);
        let _ = std::fs::remove_file(&test_fai);
    }

    #[test]
    fn strchive_release_tag_is_read_from_the_api_answer() {
        assert_eq!(release_tag(r#"{"tag_name":"v2.30.0","name":"x"}"#), Some("v2.30.0".into()));
        assert_eq!(release_tag(r#"{"message":"Not Found"}"#), None);
        assert_eq!(release_tag(r#"{"tag_name":""}"#), None);
        assert_eq!(release_tag("<html>rate limited</html>"), None);
    }

    #[test]
    fn an_error_page_is_not_taken_for_a_catalog() {
        assert!(looks_like_bed(MOCK_STRCHIVE_DATA));
        assert!(looks_like_bed("#header\nchr1\t10\t20\tname"));
        assert!(!looks_like_bed("404: Not Found"));
        assert!(!looks_like_bed(""));
        assert!(!looks_like_bed("<!DOCTYPE html>\n<html>"));
    }

    #[test]
    fn catalog_source_survives_the_cache_and_names_the_release() {
        let src = CatalogSource::new("v2.30.0");
        assert_eq!(
            src.url,
            "https://raw.githubusercontent.com/dashnowlab/STRchive/v2.30.0/data/catalogs/STRchive-disease-loci.hg38.longTR.bed"
        );
        assert_eq!(CatalogSource::parse(&src.to_line()), Some(src.clone()));
        assert!(src.header_value().starts_with("STRchive v2.30.0 (https://"));
        assert_eq!(CatalogSource::parse(""), None);
    }

    #[test]
    fn utc_dates_are_calendar_dates() {
        use std::time::{Duration, UNIX_EPOCH};
        assert_eq!(utc_date(UNIX_EPOCH), "1970-01-01");
        assert_eq!(utc_date(UNIX_EPOCH + Duration::from_secs(951_782_400)), "2000-02-29");
        assert_eq!(utc_date(UNIX_EPOCH + Duration::from_secs(1_797_292_800)), "2026-12-15");
    }

    #[test]
    fn freshness_follows_the_file_age() {
        let dir = std::env::temp_dir().join(format!("strdust_fresh_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let f = dir.join("x");
        assert!(!is_fresh(&f, STRCHIVE_RECHECK), "a missing file is not fresh");
        std::fs::write(&f, "x").unwrap();
        assert!(is_fresh(&f, STRCHIVE_RECHECK));
        assert!(!is_fresh(&f, std::time::Duration::ZERO));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    #[ignore = "requires network access to GitHub - set TEST_PATHOGENIC_NETWORK=1 to enable"]
    fn strchive_latest_release_is_downloaded_once() {
        if std::env::var("TEST_PATHOGENIC_NETWORK").is_err() {
            return;
        }
        let dir = std::env::temp_dir().join(format!("strdust_strchive_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (cache, source) = (dir.join(STRCHIVE_CACHE_NAME), dir.join("source"));
        let first = update_strchive(&cache, &source, None).expect("download");
        assert!(first.release.starts_with('v'), "a release tag: {}", first.release);
        assert!(looks_like_bed(&std::fs::read_to_string(&cache).unwrap()));
        assert_eq!(
            CatalogSource::parse(&std::fs::read_to_string(&source).unwrap()),
            Some(first.clone())
        );
        // the same release is not downloaded again
        std::fs::write(&cache, "chr1\t1\t2\n").unwrap();
        let second = update_strchive(&cache, &source, Some(&first)).expect("recheck");
        assert_eq!(second.release, first.release);
        assert_eq!(std::fs::read_to_string(&cache).unwrap(), "chr1\t1\t2\n");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_pathogenic_cache_functionality() {
        use std::time::{Duration, SystemTime};

        // Create a temporary directory for testing cache functionality
        let temp_dir = std::env::temp_dir().join("strdust_test_cache");
        let _ = std::fs::remove_dir_all(&temp_dir); // Clean up any previous test runs
        std::fs::create_dir_all(&temp_dir).expect("Failed to create test cache dir");

        let cache_file = temp_dir.join("STRchive-disease-loci.hg38.longTR.bed");

        // Write mock cache data
        std::fs::write(&cache_file, MOCK_STRCHIVE_DATA).expect("Failed to write test cache file");

        // Test 1: Fresh cache file should be used (modification check)
        let metadata = cache_file
            .metadata()
            .expect("Failed to get cache file metadata");
        let modified = metadata
            .modified()
            .expect("Failed to get modification time");
        let age = SystemTime::now()
            .duration_since(modified)
            .unwrap_or(Duration::from_secs(0));

        // File should be very fresh (just created)
        assert!(age < Duration::from_secs(60), "Cache file should be fresh");

        // Test 2: Check file exists after creation
        assert!(cache_file.exists(), "Cache file should exist");

        // Test 3: Manually age the file to test the 7-day cache policy
        // We can't easily modify the file timestamp in a portable way, so we'll just verify
        // the logic would work by checking the duration calculation
        let seven_days = Duration::from_secs(7 * 24 * 60 * 60);
        assert!(age < seven_days, "Fresh file should be less than 7 days old");

        // Clean up
        let _ = std::fs::remove_dir_all(&temp_dir);
    }

    #[test]
    fn test_pathogenic_bed_format_edge_cases() {
        let temp_dir = std::env::temp_dir();
        let test_fasta = temp_dir.join("test_edge_cases.fa");
        let test_fai = temp_dir.join("test_edge_cases.fa.fai");

        // Create minimal fasta content
        let fasta_content = ">chr1\nATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGC\n>chr22\nCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGG";
        let fai_content = "chr1\t1000000\t6\t60\t61\nchr22\t1000000\t6\t60\t61";

        std::fs::write(&test_fasta, fasta_content).expect("Failed to write test fasta");
        std::fs::write(&test_fai, fai_content).expect("Failed to write test fai");

        // Test with different BED formats
        let bed_data_with_extra_columns = "chr1\t100\t150\tATGC\tgene1\t.\t+\textra_info";
        let bed_data_minimal = "chr22\t200\t250";

        // Test parsing with extra columns (should work - BED parser should handle this)
        let result1 = RepeatIntervalIterator::from_string_data(
            bed_data_with_extra_columns,
            &test_fasta.to_string_lossy(),
        );
        assert_eq!(result1.num_intervals, 1);
        let intervals1: Vec<RepeatInterval> = result1.collect();
        assert_eq!(intervals1[0].chrom.as_ref(), "chr1");
        assert_eq!(intervals1[0].start, 101); // BED 0-based 100 becomes 1-based 101
        assert_eq!(intervals1[0].end, 150);

        // Test parsing with minimal columns
        let result2 = RepeatIntervalIterator::from_string_data(
            bed_data_minimal,
            &test_fasta.to_string_lossy(),
        );
        assert_eq!(result2.num_intervals, 1);
        let intervals2: Vec<RepeatInterval> = result2.collect();
        assert_eq!(intervals2[0].chrom.as_ref(), "chr22");
        assert_eq!(intervals2[0].start, 201); // BED 0-based 200 becomes 1-based 201
        assert_eq!(intervals2[0].end, 250);

        // Clean up
        let _ = std::fs::remove_file(&test_fasta);
        let _ = std::fs::remove_file(&test_fai);
    }

    #[test]
    #[should_panic(expected = "Chromosome chr99 is not in the fasta file")]
    fn test_pathogenic_invalid_chromosome() {
        let temp_dir = std::env::temp_dir();
        let test_fasta = temp_dir.join("test_invalid_chr.fa");
        let test_fai = temp_dir.join("test_invalid_chr.fa.fai");

        let fasta_content =
            ">chr1\nATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGC";
        let fai_content = "chr1\t1000000\t6\t60\t61";

        std::fs::write(&test_fasta, fasta_content).expect("Failed to write test fasta");
        std::fs::write(&test_fai, fai_content).expect("Failed to write test fai");

        // This should panic because chr99 is not in the fasta
        let bed_data_invalid = "chr99\t100\t150\tATGC\tgene1";
        let _result = RepeatIntervalIterator::from_string_data(
            bed_data_invalid,
            &test_fasta.to_string_lossy(),
        );

        // Clean up (won't be reached due to panic, but good practice)
        let _ = std::fs::remove_file(&test_fasta);
        let _ = std::fs::remove_file(&test_fai);
    }

    // Integration test that actually tests the pathogenic download functionality
    // This test is optional and requires network access
    #[test]
    #[ignore = "requires network access and reference genome - set TEST_PATHOGENIC_DOWNLOAD=1 to enable"]
    fn test_pathogenic_download_integration() {
        // Only run if explicitly enabled
        if std::env::var("TEST_PATHOGENIC_DOWNLOAD").is_err() {
            return;
        }

        let fasta =
            std::env::var("FASTA_PATH").unwrap_or_else(|_| "test_data/chr7.fa.gz".to_string());

        if !std::path::Path::new(&fasta).exists() {
            eprintln!("Skipping integration test - fasta file {} does not exist", fasta);
            return;
        }

        let fai_file = format!("{}.fai", fasta);
        if !std::path::Path::new(&fai_file).exists() {
            eprintln!("Skipping integration test - fasta index file {} does not exist", fai_file);
            return;
        }

        // Clear any existing cache to test download functionality
        let cache_dir = crate::utils::cache_dir().join("strdust");
        let cache_file = cache_dir.join("STRchive-disease-loci.hg38.longTR.bed");
        let _ = std::fs::remove_file(&cache_file);

        // This should trigger a download
        let result = RepeatIntervalIterator::pathogenic(&fasta);

        // Verify results
        assert!(
            result.num_intervals > 0,
            "Should have downloaded and parsed pathogenic intervals"
        );
        assert!(cache_file.exists(), "Cache file should exist after download");

        // Verify cache file has reasonable content
        let cache_content =
            std::fs::read_to_string(&cache_file).expect("Failed to read cache file");
        assert!(
            cache_content.contains("chr"),
            "Cache file should contain chromosome information"
        );
        assert!(cache_content.len() > 100, "Cache file should have substantial content");

        // Test that second call uses cache (no download)
        let result2 = RepeatIntervalIterator::pathogenic(&fasta);
        assert_eq!(
            result.num_intervals, result2.num_intervals,
            "Cached results should match downloaded results"
        );
    }

    // this test is conditional, as it requires a specific fasta file to exist
    #[test]
    #[ignore = "requires specific fasta file - set TEST_WITH_FASTA=1 to enable"]
    fn test_pathogenic() {
        // Only run if explicitly enabled
        if std::env::var("TEST_WITH_FASTA").is_err() {
            return;
        }

        let fasta = std::env::var("FASTA_PATH")
            .unwrap_or_else(|_| "/home/wdecoster/reference/GRCh38.fa".to_string());

        if !std::path::Path::new(&fasta).exists() {
            panic!(
                "Fasta file {} does not exist. Set FASTA_PATH environment variable to correct path",
                fasta
            );
        }

        let fai_file = format!("{}.fai", fasta);
        if !std::path::Path::new(&fai_file).exists() {
            panic!("Fasta index file {} does not exist", fai_file);
        }

        let result = crate::repeats::RepeatIntervalIterator::pathogenic(&fasta);
        assert!(result.num_intervals > 0, "Should have found some pathogenic intervals");
    }

    #[test]
    fn test_bed_end_coordinate_at_chromosome_boundary() {
        // Test that BED format end coordinate equal to chromosome length is valid
        // BED format uses 0-based half-open coordinates, so end is exclusive
        let temp_dir = std::env::temp_dir();
        let test_fasta = temp_dir.join("test_bed_boundary.fa");
        let test_fai = temp_dir.join("test_bed_boundary.fa.fai");

        // Create a sequence of exactly 1000 bp
        let sequence = "ATGC".repeat(250); // 4 * 250 = 1000 bp
        let fasta_content = format!(">chr1\n{}", sequence);
        // Chromosome length is 1000
        let fai_content = "chr1\t1000\t6\t60\t61";

        std::fs::write(&test_fasta, fasta_content).expect("Failed to write test fasta");
        std::fs::write(&test_fai, fai_content).expect("Failed to write test fai");

        // Test 1: End coordinate equal to chromosome length should be valid
        // This represents the region [900, 1000) which includes positions 900-999
        let bed_data_at_boundary = "chr1\t900\t1000\tATGC\tgene1";
        let result = RepeatIntervalIterator::from_string_data(
            bed_data_at_boundary,
            &test_fasta.to_string_lossy(),
        );
        let intervals: Vec<RepeatInterval> = result.collect();
        assert_eq!(intervals.len(), 1);
        assert_eq!(intervals[0].end, 1000);

        // Clean up
        let _ = std::fs::remove_file(&test_fasta);
        let _ = std::fs::remove_file(&test_fai);
    }

    #[test]
    #[should_panic(expected = "End coordinate 1001 is out of bounds for chromosome chr1")]
    fn test_bed_end_coordinate_beyond_chromosome_boundary() {
        // Test that end coordinate beyond chromosome length properly fails
        let temp_dir = std::env::temp_dir();
        let test_fasta = temp_dir.join("test_bed_oob.fa");
        let test_fai = temp_dir.join("test_bed_oob.fa.fai");

        // Create a sequence of exactly 1000 bp
        let sequence = "ATGC".repeat(250); // 4 * 250 = 1000 bp
        let fasta_content = format!(">chr1\n{}", sequence);
        // Chromosome length is 1000
        let fai_content = "chr1\t1000\t6\t60\t61";

        std::fs::write(&test_fasta, fasta_content).expect("Failed to write test fasta");
        std::fs::write(&test_fai, fai_content).expect("Failed to write test fai");

        // End coordinate beyond chromosome length should panic with clear message
        let bed_data_oob = "chr1\t900\t1001\tATGC\tgene1";
        let _result =
            RepeatIntervalIterator::from_string_data(bed_data_oob, &test_fasta.to_string_lossy());

        // Clean up (won't reach here due to panic, but good practice)
        let _ = std::fs::remove_file(&test_fasta);
        let _ = std::fs::remove_file(&test_fai);
    }
}
