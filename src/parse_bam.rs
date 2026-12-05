use log::warn;
use rand::SeedableRng;
use rand::rngs::StdRng;
use rand::seq::SliceRandom;
use rust_htslib::bam;
use rust_htslib::bam::Read;
use rust_htslib::bam::ext::BamRecordExtensions;
use rust_htslib::bam::record::Aux;
use std::env;
use url::Url;

/// Fixed seed for read downsampling, mirroring `consensus::DOWNSAMPLE_SEED`. Both exist so
/// that two runs with the same arguments produce the same genotypes.
const DOWNSAMPLE_SEED: u64 = 42;

/// Net length difference from the reference over `[start - 1, end]`, counting every indel
/// and clip regardless of size. Used to decide whether a locus can be called homozygous
/// reference without aligning, where even a one-base difference disqualifies it.
///
/// `start` is 1-based (as in [`crate::repeats::RepeatInterval`]) while `reference_position`
/// walks in 0-based coordinates, so the bound is `start - 1`; the comparison is inclusive
/// at both ends because an aligner overwhelmingly places a repeat's indel on the repeat's
/// own first base, and excluding the boundary made the check blind to exactly the events it
/// exists to detect.
pub fn calculate_all_length_diff_from_cigar(
    record: &rust_htslib::bam::Record,
    start: u32,
    end: u32,
) -> i64 {
    let mut length_diff: i64 = 0;
    // the repeat occupies 0-based [start - 1, end); an indel on either boundary belongs to it
    let start = start.saturating_sub(1);
    let mut reference_position = record.reference_start() as u32;

    for entry in record.cigar().iter() {
        match entry {
            rust_htslib::bam::record::Cigar::Match(len)
            | rust_htslib::bam::record::Cigar::Equal(len)
            | rust_htslib::bam::record::Cigar::Diff(len) => {
                reference_position += *len;
            }
            rust_htslib::bam::record::Cigar::Del(len) => {
                if start <= reference_position && reference_position <= end {
                    length_diff -= i64::from(*len);
                }
                reference_position += *len;
            }
            rust_htslib::bam::record::Cigar::SoftClip(len)
                if start <= reference_position && reference_position <= end =>
            {
                length_diff += i64::from(*len);
            }
            rust_htslib::bam::record::Cigar::Ins(len)
                if start <= reference_position && reference_position <= end =>
            {
                length_diff += i64::from(*len);
            }
            rust_htslib::bam::record::Cigar::RefSkip(len) => reference_position += *len,
            _ => (),
        }
    }

    length_diff
}

/// Only insertions of at least this size may be taken in from the flank. One- and two-base
/// indels are everywhere in long-read alignments; counting them would let ordinary
/// sequencing noise beside the locus change the reported allele length. Weakly determined:
/// on the sample tested, anything from 3 to 10 performs within noise of the other.
const FLANK_MIN_INDEL: i64 = 3;
/// Minimum size of a clip that makes a read unusable near the locus.
const CLIP_MIN_LEN: i64 = 10;

/// A read whose alignment terminates (soft- or hard-clips) within this many bases of the
/// repeat cannot be trusted to have aligned through it: the clipped bases may be repeat
/// sequence the aligner gave up on, which is exactly what a large expansion looks like.
/// Such reads are dropped, which hands the locus to the alignment path once too few are
/// left - over-rejecting only costs time, under-rejecting costs a false reference call.
const CLIP_SEARCH: i64 = 100;

/// A clip at least this long at the repeat is evidence of an allele the read does not span
/// (#34): reads from an expansion longer than themselves, or that the aligner split, end in a
/// large clip right at the repeat edge, while reads from the other haplotype pass through.
/// Far above the clips sequencing noise leaves, and well below any expansion worth flagging.
const CLIP_EVIDENCE_MIN: i64 = 100;

/// How far a supplementary piece may overlap the primary in the read and still be taken as the
/// rest of it: aligners let neighbouring pieces share a few tens of bases. A piece further back
/// in the read (e.g. units of a tandem duplication aligned to the reference again) is not where
/// the read resumes past the repeat, and would collapse the estimate to nothing.
const SPLIT_OVERLAP_MAX: i64 = 50;

/// Evidence that a primary alignment ending at the repeat belongs to an allele too long for
/// the read to span, as a lower bound of that allele's length (the larger if both ends
/// qualify): the clip with which it ends there, if at least [`CLIP_EVIDENCE_MIN`].
///
/// A read the aligner split at the repeat, with a supplementary piece (`SA` tag) continuing
/// on the far side, did cross it: its clip is the rest of the read, not the allele. Its
/// allele is then estimated from the gap between the two pieces instead (see
/// [`split_allele_length`]), and it is evidence only if that is at least
/// [`CLIP_EVIDENCE_MIN`] longer than the reference. Otherwise, a clip whose bases the aligner
/// confidently placed elsewhere counts only up to the first such piece (see
/// [`unexplained_clip`]), and not at all if that leaves less than [`CLIP_EVIDENCE_MIN`].
/// Supplementary pieces of the same read are not counted again.
pub fn repeat_clip(record: &bam::Record, chrom: &str, start: u32, end: u32) -> Option<u32> {
    use rust_htslib::bam::record::Cigar;
    if record.is_secondary() || record.is_supplementary() || record.is_unmapped() {
        return None;
    }
    let (repeat_lo, repeat_hi) = (i64::from(start) - 1, i64::from(end));
    // a hard clip may sit outside a soft clip, so both count towards an end's clip
    let clip_len = |ops: &mut dyn Iterator<Item = &Cigar>| -> u32 {
        ops.take(2)
            .map(|op| match op {
                Cigar::SoftClip(l) | Cigar::HardClip(l) => *l,
                _ => 0,
            })
            .sum()
    };
    let cigar = record.cigar();
    let leading = clip_len(&mut cigar.iter());
    let trailing = clip_len(&mut cigar.iter().rev());
    // only parsed for a read that clips at the repeat, which few do
    let mut pieces: Option<Vec<Piece>> = None;
    [
        (leading, record.reference_start(), false),
        (trailing, record.reference_end(), true),
    ]
    .into_iter()
    .filter(|&(len, pos, _)| {
        i64::from(len) >= CLIP_EVIDENCE_MIN && clips_into_locus(pos, repeat_lo, repeat_hi)
    })
    .filter_map(|(len, _, right)| {
        let pieces = pieces.get_or_insert_with(|| supplementary_pieces(record, chrom));
        match split_allele_length(record, pieces, right, len, repeat_lo, repeat_hi) {
            Some(allele) => (allele - (repeat_hi - repeat_lo) >= CLIP_EVIDENCE_MIN)
                .then(|| u32::try_from(allele).unwrap_or(u32::MAX)),
            None => {
                let unexplained =
                    unexplained_clip(record, pieces, right, len, repeat_lo, repeat_hi);
                (unexplained >= CLIP_EVIDENCE_MIN)
                    .then(|| u32::try_from(unexplained).unwrap_or(u32::MAX))
            }
        }
    })
    .max()
}

/// A supplementary alignment of a read, from its `SA` tag
struct Piece {
    /// on the primary's chromosome and strand, so its coordinates compare with the primary's
    collinear: bool,
    /// on the primary's chromosome, either strand
    same_chrom: bool,
    /// aligned to the reverse strand
    reverse: bool,
    /// mapping quality the `SA` entry reports
    mapq: u8,
    /// 0-based reference start and end
    start: i64,
    end: i64,
    /// read bases before the piece, and aligned in it, in the orientation of the alignment
    query_before: i64,
    query_aligned: i64,
}

/// The supplementary alignments of `record`, from its `SA` tag; `chrom` is the record's own
/// chromosome, as the tag would name it
fn supplementary_pieces(record: &bam::Record, chrom: &str) -> Vec<Piece> {
    let Ok(Aux::String(sa)) = record.aux(b"SA") else {
        return vec![];
    };
    let strand = if record.is_reverse() { "-" } else { "+" };
    sa.split(';')
        .filter_map(|entry| {
            let fields: Vec<&str> = entry.split(',').collect();
            if fields.len() < 5 {
                return None;
            }
            let start = fields[1].parse::<i64>().ok()? - 1;
            let cigar = bam::record::CigarString::try_from(fields[3].as_bytes()).ok()?;
            let (mut ref_len, mut query_aligned, mut query_before, mut aligned_yet) =
                (0i64, 0i64, 0i64, false);
            for op in cigar.iter() {
                use rust_htslib::bam::record::Cigar::*;
                match op {
                    Match(l) | Equal(l) | Diff(l) => {
                        ref_len += i64::from(*l);
                        query_aligned += i64::from(*l);
                        aligned_yet = true;
                    }
                    Ins(l) => query_aligned += i64::from(*l),
                    Del(l) | RefSkip(l) => ref_len += i64::from(*l),
                    SoftClip(l) | HardClip(l) if !aligned_yet => query_before += i64::from(*l),
                    _ => {}
                }
            }
            Some(Piece {
                collinear: fields[0] == chrom && fields[2] == strand,
                reverse: fields[2] == "-",
                same_chrom: fields[0] == chrom,
                mapq: fields[4].parse().unwrap_or(0),
                start,
                end: start + ref_len,
                query_before,
                query_aligned,
            })
        })
        .collect()
}

/// A supplementary piece at least this confidently placed accounts for the read bases it
/// aligns; repeat sequence placed in another copy of the repeat maps ambiguously, far below it.
const ELSEWHERE_MIN_MAPQ: u8 = 20;

/// How much of a clip at the repeat is unexplained: the read bases between the end of the
/// primary alignment and the nearest supplementary piece that confidently aligns the rest of
/// the clip, anywhere in the genome (the whole clip if there is none). A clip that the aligner
/// placed elsewhere is the rest of a chimeric read or a neighbouring rearrangement, not an
/// allele too long for the read: 15-220 kb clips at 19-133 bp loci flagged HG002 with
/// UNSPANNED_EXPANSION before this. A piece on the repeat itself (`[repeat_lo, repeat_hi)`,
/// give or take [`CLIP_SEARCH`]) does not count: at a long expansion aligners place chunks
/// of it back onto the reference repeat, and those bases are the allele.
fn unexplained_clip(
    record: &bam::Record,
    pieces: &[Piece],
    right: bool,
    clip: u32,
    repeat_lo: i64,
    repeat_hi: i64,
) -> i64 {
    let (leading, trailing, aligned) = query_layout(record);
    let read_len = leading + aligned + trailing;
    let clip = i64::from(clip);
    pieces
        .iter()
        .filter(|piece| piece.mapq >= ELSEWHERE_MIN_MAPQ)
        .filter(|piece| {
            !(piece.same_chrom
                && piece.start < repeat_hi + CLIP_SEARCH
                && piece.end > repeat_lo - CLIP_SEARCH)
        })
        .filter_map(|piece| {
            // the piece's read bases in the orientation of the primary alignment
            let (lo, hi) = if piece.reverse == record.is_reverse() {
                (piece.query_before, piece.query_before + piece.query_aligned)
            } else {
                (
                    read_len - piece.query_before - piece.query_aligned,
                    read_len - piece.query_before,
                )
            };
            let gap = if right {
                lo - (read_len - trailing)
            } else {
                leading - hi
            };
            (gap >= -SPLIT_OVERLAP_MAX).then_some(gap.max(0))
        })
        .min()
        .map_or(clip, |gap| gap.min(clip))
}

/// The leading clip, trailing clip and aligned read bases of the primary, soft and hard clips
/// alike
fn query_layout(record: &bam::Record) -> (i64, i64, i64) {
    use rust_htslib::bam::record::Cigar;
    let cigar = record.cigar();
    let clip = |ops: &mut dyn Iterator<Item = &Cigar>| -> i64 {
        ops.take_while(|op| matches!(op, Cigar::SoftClip(_) | Cigar::HardClip(_)))
            .map(|op| i64::from(op.len()))
            .sum()
    };
    let leading = clip(&mut cigar.iter());
    let trailing = clip(&mut cigar.iter().rev());
    let aligned = cigar
        .iter()
        .filter(|op| {
            matches!(op, Cigar::Match(_) | Cigar::Ins(_) | Cigar::Equal(_) | Cigar::Diff(_))
        })
        .map(|op| i64::from(op.len()))
        .sum();
    (leading, trailing, aligned)
}

/// An identifier for a read split over several alignments, the same from each of them, so a
/// supplementary alignment can be matched to its primary without read names (which are not
/// decoded from CRAM, as that costs time); `None` for a read aligned in one piece.
///
/// Every alignment of a split read lists the others in its `SA` tag, so the set of pieces (the
/// alignment itself plus its `SA` entries) is the same from each piece. A piece is described by
/// its chromosome, 1-based position, strand, leading clip and reference span, which each piece
/// reports the same way whether its clips are soft or hard, so reads that start and split at
/// the same positions (as in targeted sequencing) still differ by where in the read they split.
/// `chrom` is the record's own chromosome, as the `SA` tag would name it. Taken from inquiSTR.
pub fn molecule_id(record: &bam::Record, chrom: &str) -> Option<u64> {
    use rust_htslib::bam::record::Cigar;
    use std::hash::{Hash, Hasher};
    let Ok(Aux::String(sa)) = record.aux(b"SA") else {
        return None;
    };
    let clip_and_span = |cigar: &[Cigar]| -> (u32, u32) {
        let (mut clip, mut span, mut leading) = (0, 0, true);
        for op in cigar {
            match op {
                Cigar::SoftClip(l) | Cigar::HardClip(l) if leading => clip += l,
                Cigar::Match(l)
                | Cigar::Del(l)
                | Cigar::RefSkip(l)
                | Cigar::Equal(l)
                | Cigar::Diff(l) => {
                    leading = false;
                    span += l;
                }
                _ => leading = false,
            }
        }
        (clip, span)
    };
    let (clip, span) = clip_and_span(&record.cigar());
    let mut pieces = vec![(chrom, record.pos() + 1, record.is_reverse(), clip, span)];
    for entry in sa.split(';').filter(|e| !e.is_empty()) {
        let fields: Vec<&str> = entry.split(',').collect();
        if fields.len() < 4 {
            return None;
        }
        let cigar = bam::record::CigarString::try_from(fields[3].as_bytes()).ok()?;
        let (clip, span) = clip_and_span(&cigar);
        pieces.push((fields[0], fields[1].parse().ok()?, fields[2] == "-", clip, span));
    }
    pieces.sort_unstable();
    let mut hasher = std::hash::DefaultHasher::new();
    pieces.hash(&mut hasher);
    Some(hasher.finish())
}

/// The allele length a split read carries over the repeat `[repeat_lo, repeat_hi)`, if one of
/// its supplementary `pieces` continues on the far side of the repeat from the end of the
/// primary alignment that clips there (the `right` end, or the left one), within reach of its
/// `clip`ped bases. The read bases between the two pieces, less the reference between them,
/// are what the allele has beyond the reference.
fn split_allele_length(
    record: &bam::Record,
    pieces: &[Piece],
    right: bool,
    clip: u32,
    repeat_lo: i64,
    repeat_hi: i64,
) -> Option<i64> {
    use rust_htslib::bam::record::Cigar;
    let clip = i64::from(clip);
    let cigar = record.cigar();
    let leading: i64 = cigar
        .iter()
        .take_while(|op| matches!(op, Cigar::SoftClip(_) | Cigar::HardClip(_)))
        .map(|op| i64::from(op.len()))
        .sum();
    let aligned: i64 = cigar
        .iter()
        .filter(|op| {
            matches!(op, Cigar::Match(_) | Cigar::Ins(_) | Cigar::Equal(_) | Cigar::Diff(_))
        })
        .map(|op| i64::from(op.len()))
        .sum();
    let (primary_start, primary_end) = (record.reference_start(), record.reference_end());
    pieces
        .iter()
        .filter(|piece| piece.collinear)
        .filter_map(|piece| {
            let (read_gap, ref_gap) = if right {
                // the piece follows the primary, in the read and on the reference
                if piece.start < repeat_hi - CLIP_SEARCH || piece.start > repeat_hi + clip {
                    return None;
                }
                (piece.query_before - (leading + aligned), piece.start - primary_end)
            } else {
                if piece.end > repeat_lo + CLIP_SEARCH || piece.end < repeat_lo - clip {
                    return None;
                }
                (leading - (piece.query_before + piece.query_aligned), primary_start - piece.end)
            };
            if read_gap < -SPLIT_OVERLAP_MAX {
                return None;
            }
            Some((repeat_hi - repeat_lo + read_gap - ref_gap).max(0))
        })
        .max()
}

/// Slice the repeat allele straight out of the existing alignment.
///
/// Walks the CIGAR of `record` and returns the read bases the aligner placed over the
/// repeat interval: reference-matching repeat copies as well as insertions, shortened by
/// deletions. This is the same quantity the alignment-based path recovers as an insertion
/// against the repeat-compressed reference, but without re-aligning anything.
///
/// Aligners do not agree with each other, or between reads, about where a large insertion
/// belongs: at one locus the same ~900 bp insertion is placed anywhere across a 30 bp
/// stretch. Insertions of at least [`FLANK_MIN_INDEL`] bases lying within `flank` bases of
/// the interval are therefore counted towards the allele as well. The allele grows by
/// exactly their length; the bases kept are the ones nearest the repeat rather than the
/// inserted ones themselves, which leaves the length exact and the sequence approximate in
/// that (uncommon) case.
///
/// Deletions need no such tolerance: a deletion has a reference span, so one that belongs
/// to the repeat overlaps the interval and is already reflected in the slice. A deletion
/// lying entirely outside is a neighbouring event and must not shorten the allele.
///
/// Returns `None` when the read does not fully span the padded window, when it clips within
/// [`CLIP_SEARCH`] bases of the repeat, or when the repeat is deleted from the read
/// entirely; the alignment path likewise reports no insertion for such a read.
pub fn repeat_sequence_from_alignment(
    record: &bam::Record,
    start: u32,
    end: u32,
    flank: u32,
) -> Option<Vec<u8>> {
    use rust_htslib::bam::record::Cigar;

    // repeat.start is 1-based inclusive and repeat.end is the BED end, so the repeat
    // occupies 0-based [start - 1, end) - the same span the repeat-compressed reference
    // excises between its two flanks.
    let repeat_lo = i64::from(start) - 1;
    let repeat_hi = i64::from(end);
    let flank = i64::from(flank);
    // query offsets wanted for, in ascending order: the outer edge of the left flank, the
    // repeat start, the repeat end, and the outer edge of the right flank
    let targets = [repeat_lo - flank, repeat_lo, repeat_hi, repeat_hi + flank];
    let mut anchors = [None::<i64>; 4];
    // lengths of the qualifying insertions sitting in either flank
    let (mut left_insertions, mut right_insertions) = (0i64, 0i64);

    let mut ref_pos = record.reference_start();
    if ref_pos > targets[0] {
        return None; // read starts inside the window
    }
    let mut q_pos: i64 = 0;

    for entry in record.cigar().iter() {
        match entry {
            Cigar::Match(l) | Cigar::Equal(l) | Cigar::Diff(l) => {
                let l = i64::from(*l);
                set_anchors(&mut anchors, &targets, ref_pos, l, q_pos, true);
                ref_pos += l;
                q_pos += l;
            }
            Cigar::Ins(l) => {
                let l = i64::from(*l);
                // an insertion on either boundary of the repeat already falls inside the
                // slice, so only the ones strictly out in a flank are counted here
                if l >= FLANK_MIN_INDEL {
                    if ref_pos >= targets[0] && ref_pos < targets[1] {
                        left_insertions += l;
                    } else if ref_pos > targets[2] && ref_pos <= targets[3] {
                        right_insertions += l;
                    }
                }
                q_pos += l;
            }
            Cigar::Del(l) | Cigar::RefSkip(l) => {
                let l = i64::from(*l);
                set_anchors(&mut anchors, &targets, ref_pos, l, q_pos, false);
                ref_pos += l;
            }
            Cigar::SoftClip(l) => {
                if i64::from(*l) >= CLIP_MIN_LEN && clips_into_locus(ref_pos, repeat_lo, repeat_hi)
                {
                    return None;
                }
                q_pos += i64::from(*l);
            }
            Cigar::HardClip(l) => {
                if i64::from(*l) >= CLIP_MIN_LEN && clips_into_locus(ref_pos, repeat_lo, repeat_hi)
                {
                    return None;
                }
            }
            Cigar::Pad(_) => (),
        }
        // stop once the window is behind us and no clip can still reach back to the locus
        if anchors[3].is_some() && ref_pos > repeat_hi + CLIP_SEARCH {
            break;
        }
    }
    // a read whose alignment ends flush with the window edge still spans it
    if anchors[3].is_none() && ref_pos >= targets[3] {
        anchors[3] = Some(q_pos);
    }

    let (win_lo, rep_lo, rep_hi, win_hi) = (anchors[0]?, anchors[1]?, anchors[2]?, anchors[3]?);
    // the allele is the repeat itself plus the insertions rescued from the flanks; take
    // those extra bases from the query sequence adjoining the repeat, without ever
    // reaching past the flank the aligner actually gave us
    let lo = (rep_lo - left_insertions).max(win_lo);
    let hi = (rep_hi + right_insertions).min(win_hi);
    if hi <= lo {
        return None;
    }
    let seq = record.seq();
    if hi as usize > seq.len() {
        return None;
    }
    // decode only the window: `as_bytes()` would unpack the whole (tens of kb) read for
    // the handful of bases the repeat actually needs
    Some(
        (lo as usize..hi as usize)
            .map(|i| seq[i].to_ascii_uppercase())
            .collect(),
    )
}

/// Record the query offset of every window edge this CIGAR operation reaches.
///
/// `q_pos` is the operation's query offset; an operation that consumes only reference (a
/// deletion) maps every reference position inside it to that same offset. The repeat start
/// and the left window edge are claimed as soon as the operation reaches them, so that an
/// insertion sitting on that boundary falls inside the slice; the repeat end and the right
/// edge are claimed only once the operation moves past them, for the same reason.
fn set_anchors(
    anchors: &mut [Option<i64>; 4],
    targets: &[i64; 4],
    ref_pos: i64,
    len: i64,
    q_pos: i64,
    consumes_query: bool,
) {
    for (i, (anchor, target)) in anchors.iter_mut().zip(targets.iter()).enumerate() {
        let reached = if i < 2 {
            ref_pos + len >= *target
        } else {
            ref_pos + len > *target
        };
        if anchor.is_none() && reached {
            *anchor = Some(if consumes_query {
                q_pos + (*target - ref_pos).max(0)
            } else {
                q_pos
            });
        }
    }
}

/// Whether an alignment that terminates at `ref_pos` does so close enough to the repeat
/// that its clipped bases might be repeat sequence.
fn clips_into_locus(ref_pos: i64, repeat_lo: i64, repeat_hi: i64) -> bool {
    ref_pos >= repeat_lo - CLIP_SEARCH && ref_pos <= repeat_hi + CLIP_SEARCH
}

pub struct Reads {
    pub phase0: Vec<Vec<u8>>, // Unphased or haploid reads
    pub phase1: Vec<Vec<u8>>, // Phase 1 reads (phased mode)
    pub phase2: Vec<Vec<u8>>, // Phase 2 reads (phased mode)
    pub ps: Option<u32>,
    /// True when the stored sequences are already the repeat alleles sliced out of the
    /// alignment (`--fast`), rather than whole reads still to be re-aligned.
    pub sliced: bool,
    /// Clip lengths of the reads clipped at the repeat (see [`repeat_clip`]) per phase
    /// 0/1/2: evidence of an allele too long for the reads to span.
    pub clipped: [Vec<u32>; 3],
    /// Reads routed to phase 0/1/2 before `--mode fast` drops the ones that do not span the
    /// locus: whether the HP tags could support a call per haplotype at all.
    pub tagged: [usize; 3],
}

impl Reads {
    /// Returns true if all phase vectors are empty
    pub fn is_empty(&self) -> bool {
        self.phase0.is_empty() && self.phase1.is_empty() && self.phase2.is_empty()
    }
}

/// Sets up the CURL_CA_BUNDLE environment variable for HTTPS/S3 access
/// Tries to use a CA bundle from standard locations, with appropriate fallbacks
fn setup_ssl_certificates() {
    // Only configure if not already set by the user
    if env::var("CURL_CA_BUNDLE").is_ok() {
        return;
    }

    // Common CA bundle locations across different systems
    let possible_paths = vec![
        "/etc/ssl/certs/ca-certificates.crt",     // Debian/Ubuntu
        "/etc/pki/tls/certs/ca-bundle.crt",       // RHEL/CentOS/Amazon Linux
        "/etc/ssl/ca-bundle.pem",                 // SUSE
        "/usr/local/share/certs/ca-root-nss.crt", // FreeBSD
        "/usr/local/etc/openssl/cert.pem",        // macOS Homebrew
        "/etc/ssl/cert.pem",                      // macOS/OpenBSD
    ];

    // Try each path in order
    for path in possible_paths {
        if std::path::Path::new(path).exists() {
            unsafe { env::set_var("CURL_CA_BUNDLE", path) };
            return;
        }
    }

    // None of the paths exist, warn the user
    warn!(
        "Could not find a valid CA certificate bundle for HTTPS/S3 access. \
        HTTPS/S3 connections may fail. Set the CURL_CA_BUNDLE environment \
        variable to the path of your system's CA certificate bundle."
    );
}

pub fn create_bam_reader(bamf: &str, fasta: &str) -> bam::IndexedReader {
    let mut bam = if bamf.starts_with("s3") || bamf.starts_with("https://") {
        setup_ssl_certificates();
        bam::IndexedReader::from_url(&Url::parse(bamf).expect("Failed to parse URL"))
            .unwrap_or_else(|err| panic!("Error opening remote BAM: {err}"))
    } else {
        bam::IndexedReader::from_path(bamf)
            .unwrap_or_else(|err| panic!("Error opening local BAM: {err}"))
    };
    if bamf.ends_with(".cram") {
        bam.set_cram_options(
            hts_sys::hts_fmt_option_CRAM_OPT_REQUIRED_FIELDS,
            hts_sys::sam_fields_SAM_AUX
                | hts_sys::sam_fields_SAM_MAPQ
                | hts_sys::sam_fields_SAM_SEQ,
        )
        .expect("Failed setting cram options");
        bam.set_reference(fasta)
            .expect("Failed setting reference for CRAM file");
    }
    bam
}

/// Downsample a vector of reads to a maximum number in-place.
///
/// Seeded with a constant, for the same reason [`crate::consensus`] seeds its own
/// downsampling: which reads are kept is a performance measure, not a genotyping decision,
/// so it must not make the output depend on the run. With the thread RNG this used
/// previously, any locus above the read cap could report a different allele length on a
/// second identical invocation, which silently put a floor under how small a difference a
/// benchmark could resolve.
pub fn downsample_reads_inplace<T>(phase_reads: &mut Vec<T>, max_reads: usize) {
    let n_reads = phase_reads.len();
    if n_reads <= max_reads {
        return; // No downsampling needed
    }

    // Use partial_shuffle for efficient random selection
    // Shuffles the first max_reads elements randomly from the full vector
    let mut rng = StdRng::seed_from_u64(DOWNSAMPLE_SEED);
    phase_reads.partial_shuffle(&mut rng, max_reads);

    // Keep only the first max_reads elements
    phase_reads.truncate(max_reads);
}

/// Process already-collected BAM records into phased read sequences
///
/// This function takes a vector of pre-fetched BAM records and extracts their sequences
/// according to phase, avoiding a second BAM fetch operation. Used by the fast reference
/// check path to eliminate redundant I/O.
///
/// # Arguments
/// * `records` - Pre-collected BAM records
/// * `repeat` - STR target region (for logging)
/// * `unphased` - Whether to treat reads as unphased
/// * `max_number_reads` - Maximum reads per haplotype (-1 = all reads)
///
/// # Returns
/// Some(Reads) with phased sequences, or None if no reads found
pub fn process_collected_reads(
    records: Vec<bam::Record>,
    repeat: &crate::repeats::RepeatInterval,
    unphased: bool,
    max_number_reads: isize,
) -> Option<Reads> {
    // Create struct and populate directly
    let mut reads = Reads {
        phase0: Vec::new(),
        phase1: Vec::new(),
        phase2: Vec::new(),
        ps: None,
        sliced: false,
        clipped: Default::default(),
        tagged: Default::default(),
    };

    // Extract sequences from collected records
    for r in records {
        if unphased {
            // if unphased put reads in phase 0
            reads.phase0.push(r.seq().as_bytes());
        } else {
            let phase = get_phase(&r);
            match phase {
                1 => {
                    reads.phase1.push(r.seq().as_bytes());
                }
                2 => {
                    reads.phase2.push(r.seq().as_bytes());
                }
                _ => {} // phase 0 or invalid - skip
            }
            reads.ps = get_phase_set(&r);
        }
    }

    if reads.is_empty() {
        // error/warning message depends on whether we are looking for phased reads or not
        if unphased {
            warn!("Cannot genotype {repeat}: no reads found");
        } else {
            warn!(
                "Cannot genotype {repeat}: no phased reads found. Use --unphased to genotype unphased reads."
            );
        }
        None
    } else if max_number_reads == -1 {
        // if max_number_reads is -1, use all reads without downsampling
        Some(reads)
    } else {
        // if more than <max_number_reads> spanning reads are found, randomly select just <max_number_reads> items
        // if unphased, just select <max_number_reads> reads from phase 0
        // if phased, select <max_number_reads>/2 reads from each phase
        let max_number_reads = max_number_reads as usize;

        downsample_reads_inplace(&mut reads.phase0, max_number_reads);
        downsample_reads_inplace(&mut reads.phase1, max_number_reads / 2);
        downsample_reads_inplace(&mut reads.phase2, max_number_reads / 2);

        Some(reads)
    }
}

pub fn get_overlapping_reads(
    bam: &mut bam::IndexedReader,
    repeat: &crate::repeats::RepeatInterval,
    unphased: bool,
    max_number_reads: isize,
    min_mapq: u8,
) -> Option<Reads> {
    let tid = bam
        .header()
        .tid(repeat.chrom.as_bytes())
        .unwrap_or_else(|| panic!("Invalid chromosome {}", repeat.chrom));
    // repeat.start is 1-based, but bam.fetch expects 0-based half-open coordinates
    bam.fetch((tid, repeat.start - 1, repeat.end))
        .unwrap_or_else(|err| panic!("Failure to extract reads from bam for {repeat}:\n{err}"));

    // Create struct and populate directly
    let mut reads = Reads {
        phase0: Vec::new(),
        phase1: Vec::new(),
        phase2: Vec::new(),
        ps: None,
        sliced: false,
        clipped: Default::default(),
        tagged: Default::default(),
    };

    // extract sequences spanning the repeat locus
    for r in bam.rc_records() {
        let r = r.unwrap_or_else(|err| panic!("Error reading BAM file in region {repeat}:\n{err}"));
        // skip poorly mapped reads and reads that do not span the repeat locus
        if r.mapq() < min_mapq
            || r.reference_start() > repeat.start.into()
            || r.reference_end() < repeat.end.into()
        {
            continue;
        }
        if unphased {
            // if unphased put reads in phase 0
            reads.phase0.push(r.seq().as_bytes());
        } else {
            let phase = get_phase(&r);
            match phase {
                1 => {
                    reads.phase1.push(r.seq().as_bytes());
                    reads.ps = get_phase_set(&r);
                }
                2 => {
                    reads.phase2.push(r.seq().as_bytes());
                    reads.ps = get_phase_set(&r);
                }
                _ => {} // phase 0 or invalid - skip
            }
        }
    }

    if reads.is_empty() {
        // error/warning message depends on whether we are looking for phased reads or not
        if unphased {
            warn!("Cannot genotype {repeat}: no reads found");
        } else {
            warn!(
                "Cannot genotype {repeat}: no phased reads found. Use --unphased to genotype unphased reads."
            );
        }
        None
    } else if max_number_reads == -1 {
        // if max_number_reads is -1, use all reads without downsampling
        Some(reads)
    } else {
        // if more than <max_number_reads> spanning reads are found, randomly select just <max_number_reads> items
        // if unphased, just select <max_number_reads> reads from phase 0
        // if phased, select <max_number_reads>/2 reads from each phase
        let max_number_reads = max_number_reads as usize;

        downsample_reads_inplace(&mut reads.phase0, max_number_reads);
        downsample_reads_inplace(&mut reads.phase1, max_number_reads / 2);
        downsample_reads_inplace(&mut reads.phase2, max_number_reads / 2);

        Some(reads)
    }
}

pub fn get_phase(record: &bam::Record) -> u8 {
    match record.aux(b"HP") {
        Ok(value) => match value {
            Aux::U8(v) => v,
            Aux::U16(v) => u8::try_from(v).expect("Unexpected phase identifier for HP: {v:?}"),
            Aux::I32(v) => u8::try_from(v).expect("Unexpected phase identifier for HP: {v:?}"),
            _ => panic!("Unexpected type of Aux {value:?} for HP"),
        },
        Err(_e) => 0,
    }
}

/// The phase set to genotype a locus with: the one carried by most of its HP-tagged primary
/// reads (ties go to the lowest), or None when none of them has a PS tag.
///
/// HP values only compare within one phase set (the PS tag): HP=1 in one phase block need
/// not be the same haplotype as HP=1 in the next, so near a block boundary the reads of only
/// one phase set can be split by their tags. Secondary and supplementary alignments do not
/// count: they carry the tags of their read, which may have been phased somewhere else.
pub fn main_phase_set<'a>(records: impl IntoIterator<Item = &'a bam::Record>) -> Option<u32> {
    let mut counts: std::collections::BTreeMap<u32, usize> = Default::default();
    for record in records {
        if record.is_secondary() || record.is_supplementary() {
            continue;
        }
        if matches!(get_phase(record), 1 | 2)
            && let Some(ps) = get_phase_set(record)
        {
            *counts.entry(ps).or_default() += 1;
        }
    }
    // max_by keeps the last of equal elements, so compare the phase sets in reverse to keep
    // the lowest one on a tie
    counts
        .into_iter()
        .max_by(|a, b| a.1.cmp(&b.1).then(b.0.cmp(&a.0)))
        .map(|(ps, _)| ps)
}

/// The haplotype (1 or 2) a read counts towards at a locus genotyped with phase set
/// `main_ps` (see [`main_phase_set`]), or 0: for an untagged read, and for one tagged in
/// another phase set, whose HP says nothing about the haplotypes of `main_ps`. A tagged read
/// without a PS tag keeps its HP, so data phased without phase sets are not affected.
pub fn phase_in(record: &bam::Record, main_ps: Option<u32>) -> usize {
    match get_phase(record) {
        hp @ (1 | 2) => match (main_ps, get_phase_set(record)) {
            (Some(main), Some(ps)) if ps != main => 0,
            _ => usize::from(hp),
        },
        _ => 0,
    }
}

pub fn get_phase_set(record: &bam::Record) -> Option<u32> {
    match record.aux(b"PS") {
        Ok(value) => match value {
            Aux::U32(v) => Some(v),
            Aux::I8(v) => {
                Some(u32::try_from(v).expect("Unexpected phase set identifier for PS: {v:?}"))
            }
            Aux::I16(v) => {
                Some(u32::try_from(v).expect("Unexpected phase set identifier for PS: {v:?}"))
            }
            Aux::I32(v) => {
                Some(u32::try_from(v).expect("Unexpected phase set identifier for PS: {v:?}"))
            }
            Aux::U8(v) => Some(u32::from(v)),
            Aux::U16(v) => Some(u32::from(v)),
            _ => panic!("Unexpected type of Aux {value:?} for PS"),
        },
        Err(_e) => None,
    }
}

#[test]
fn test_get_overlapping_reads() {
    let bam = String::from("test_data/small-test-phased.bam");
    let fasta = String::from("test_data/chr7.fa.gz");
    let repeat = crate::repeats::RepeatInterval {
        chrom: "chr7".into(),
        start: 154654404,
        end: 154654432,
        created: None,
        id: None,
    };
    let unphased = false;
    let mut bam = create_bam_reader(&bam, &fasta);
    let _reads = get_overlapping_reads(&mut bam, &repeat, unphased, 60, 10);
}

#[test]
#[ignore = "requires network access to ftp.1000genomes.ebi.ac.uk - set TEST_REMOTE_BAM=1 to enable"]
fn test_get_overlapping_reads_url() {
    if std::env::var("TEST_REMOTE_BAM").is_err() {
        return;
    }
    let bam = String::from(
        "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1KG_ONT_VIENNA/hg38/HG00096.hg38.cram",
    );
    let fasta = String::from("test_data/chr7.fa.gz");
    let repeat = crate::repeats::RepeatInterval {
        chrom: "chr7".into(),
        start: 154654404,
        end: 154654432,
        created: None,
        id: None,
    };
    // this sample is aligned without HP tags, so only the unphased path returns reads
    let unphased = true;
    let mut bam = create_bam_reader(&bam, &fasta);
    let reads = get_overlapping_reads(&mut bam, &repeat, unphased, 60, 10)
        .expect("Expected spanning reads from the remote CRAM");
    // the locus had 20 spanning MAPQ60 reads when this test was written; assert loosely
    // so a re-release of the file upstream does not break the test
    assert!(
        reads.phase0.len() >= 10,
        "Expected at least 10 spanning reads from the remote CRAM, got {}",
        reads.phase0.len()
    );
}

#[test]
fn test_get_phase() {
    let mut bam =
        bam::Reader::from_path("test_data/small-test-phased.bam").expect("Failed opening bam");
    let record = bam
        .records()
        .next()
        .expect("Failed to read first record from bam");
    let phase = get_phase(&record.unwrap());
    assert_eq!(phase, 2);
}

#[cfg(test)]
mod length_diff_tests {
    use super::*;
    use rust_htslib::bam::record::{Cigar, CigarString, Record};

    fn record(pos: i64, cigar: Vec<Cigar>) -> Record {
        let mut rec = Record::new();
        let query_len: u32 = cigar
            .iter()
            .map(|op| match op {
                Cigar::Match(l)
                | Cigar::Equal(l)
                | Cigar::Diff(l)
                | Cigar::Ins(l)
                | Cigar::SoftClip(l) => *l,
                _ => 0,
            })
            .sum();
        let seq = vec![b'A'; query_len as usize];
        let qual = vec![30u8; query_len as usize];
        rec.set(b"read", Some(&CigarString(cigar)), &seq, &qual);
        rec.set_pos(pos);
        rec
    }

    // repeat at 1-based 1001-1010, i.e. 0-based [1000, 1010)
    const START: u32 = 1001;
    const END: u32 = 1010;

    #[test]
    fn counts_an_insertion_at_the_first_base_of_the_repeat() {
        // Aligners overwhelmingly park a repeat's insertion on the repeat's first base.
        // Missing it here made QUICKREF call such loci homozygous reference.
        let rec = record(950, vec![Cigar::Match(50), Cigar::Ins(6), Cigar::Match(50)]);
        assert_eq!(calculate_all_length_diff_from_cigar(&rec, START, END), 6);
    }

    #[test]
    fn counts_an_indel_at_the_last_base_of_the_repeat() {
        let rec = record(950, vec![Cigar::Match(59), Cigar::Ins(4), Cigar::Match(41)]);
        assert_eq!(calculate_all_length_diff_from_cigar(&rec, START, END), 4);
        let rec = record(950, vec![Cigar::Match(59), Cigar::Del(4), Cigar::Match(41)]);
        assert_eq!(calculate_all_length_diff_from_cigar(&rec, START, END), -4);
    }

    #[test]
    fn counts_an_indel_in_the_middle_of_the_repeat() {
        let rec = record(950, vec![Cigar::Match(55), Cigar::Del(3), Cigar::Match(45)]);
        assert_eq!(calculate_all_length_diff_from_cigar(&rec, START, END), -3);
    }

    #[test]
    fn ignores_an_indel_outside_the_window() {
        let rec = record(950, vec![Cigar::Match(20), Cigar::Ins(9), Cigar::Match(80)]);
        assert_eq!(calculate_all_length_diff_from_cigar(&rec, START, END), 0);
    }

    #[test]
    fn a_clean_read_reports_no_difference() {
        let rec = record(950, vec![Cigar::Match(100)]);
        assert_eq!(calculate_all_length_diff_from_cigar(&rec, START, END), 0);
    }
}

#[cfg(test)]
mod slice_tests {
    use super::*;
    use rust_htslib::bam::record::{Cigar, CigarString, Record};

    /// Build a record at 0-based `pos` with `cigar` over `seq`.
    fn record(pos: i64, cigar: Vec<Cigar>, seq: &[u8]) -> Record {
        let mut rec = Record::new();
        let qual = vec![30u8; seq.len()];
        rec.set(b"read", Some(&CigarString(cigar)), seq, &qual);
        rec.set_pos(pos);
        rec
    }

    /// A repeat at 1-based start=1001, end=1010 occupies 0-based [1000, 1010).
    const START: u32 = 1001;
    const END: u32 = 1010;

    #[test]
    fn repeat_clip_detects_large_clips_at_the_repeat_only() {
        let seq = |n: usize| vec![b'A'; n];
        // Record::new() starts out unmapped, which the check rightly ignores
        let record = |pos, cigar, seq: &[u8]| {
            let mut rec = record(pos, cigar, seq);
            rec.unset_unmapped();
            rec
        };
        // 500 bp aligned up to the repeat end, then 300 bp clipped: an unspanned expansion
        let right = record(510, vec![Cigar::Match(500), Cigar::SoftClip(300)], &seq(800));
        assert_eq!(repeat_clip(&right, "chr1", START, END), Some(300));
        // clipped on the left, the alignment starting inside the repeat
        let left = record(1005, vec![Cigar::SoftClip(300), Cigar::Match(500)], &seq(800));
        assert_eq!(repeat_clip(&left, "chr1", START, END), Some(300));
        // hard clip outside a soft clip still counts
        let hard = record(
            510,
            vec![Cigar::Match(500), Cigar::SoftClip(5), Cigar::HardClip(400)],
            &seq(505),
        );
        assert_eq!(repeat_clip(&hard, "chr1", START, END), Some(405));
        // a small clip is noise
        let small = record(510, vec![Cigar::Match(500), Cigar::SoftClip(50)], &seq(550));
        assert_eq!(repeat_clip(&small, "chr1", START, END), None);
        // a large clip far from the repeat is not about this locus
        let far = record(0, vec![Cigar::Match(500), Cigar::SoftClip(300)], &seq(800));
        assert_eq!(repeat_clip(&far, "chr1", START, END), None);
        // a spanning read is not clipped at all
        let spanning = record(500, vec![Cigar::Match(1000)], &seq(1000));
        assert_eq!(repeat_clip(&spanning, "chr1", START, END), None);
        // a supplementary piece is not counted again
        let mut supplementary =
            record(510, vec![Cigar::Match(500), Cigar::SoftClip(300)], &seq(800));
        supplementary.set_supplementary();
        assert_eq!(repeat_clip(&supplementary, "chr1", START, END), None);
    }

    #[test]
    fn repeat_clip_of_a_split_read_is_its_estimated_allele() {
        let seq = |n: usize| vec![b'A'; n];
        let split = |pos, cigar, len, sa: &str| {
            let mut rec = record(pos, cigar, &seq(len));
            rec.unset_unmapped();
            rec.push_aux(b"SA", Aux::String(sa)).unwrap();
            rec
        };
        // 500 bp aligned up to the repeat end, the rest of the 5.5 kb read clipped; it resumes
        // right after the repeat 2,000 read bases later: a 10 bp repeat grown by 2,000 bp
        let right = split(
            510,
            vec![Cigar::Match(500), Cigar::SoftClip(5000)],
            5500,
            "chr1,1011,+,2500S3000M,60,0;",
        );
        assert_eq!(repeat_clip(&right, "chr1", START, END), Some(2010));
        // the same with only 20 bp between the pieces: a split read at a near-reference
        // allele, no evidence of an expansion, however long its clip
        let near_ref = split(
            510,
            vec![Cigar::Match(500), Cigar::SoftClip(5000)],
            5500,
            "chr1,1011,+,520S4980M,60,0;",
        );
        assert_eq!(repeat_clip(&near_ref, "chr1", START, END), None);
        // a piece elsewhere says nothing about the allele, but the clip only reaches as far as
        // the read bases it aligns: here the last 3,000, leaving 2,000 after the primary
        let elsewhere = split(
            510,
            vec![Cigar::Match(500), Cigar::SoftClip(5000)],
            5500,
            "chr2,1011,+,2500S3000M,60,0;",
        );
        assert_eq!(repeat_clip(&elsewhere, "chr1", START, END), Some(2000));
        // the same piece on the reverse strand: its CIGAR runs the other way, so its first
        // 3,000 bases (3000M2500S) are the read's last 3,000 in the primary's orientation
        let reverse = split(
            510,
            vec![Cigar::Match(500), Cigar::SoftClip(5000)],
            5500,
            "chr2,1011,-,3000M2500S,60,0;",
        );
        assert_eq!(repeat_clip(&reverse, "chr1", START, END), Some(2000));
        // the whole clip aligned elsewhere: a chimeric read, no evidence at all
        let chimeric = split(
            510,
            vec![Cigar::Match(500), Cigar::SoftClip(5000)],
            5500,
            "chr2,1011,+,500S5000M,60,0;",
        );
        assert_eq!(repeat_clip(&chimeric, "chr1", START, END), None);
        // ... unless placed ambiguously, as repeat sequence in another copy of the repeat is
        let ambiguous = split(
            510,
            vec![Cigar::Match(500), Cigar::SoftClip(5000)],
            5500,
            "chr2,1011,+,500S5000M,3,0;",
        );
        assert_eq!(repeat_clip(&ambiguous, "chr1", START, END), Some(5000));
        // a piece on the repeat itself (here the other strand, so no split estimate) is part
        // of the allele and leaves the clip whole
        let on_repeat = split(
            510,
            vec![Cigar::Match(500), Cigar::SoftClip(5000)],
            5500,
            "chr1,1001,-,500S5000M,60,0;",
        );
        assert_eq!(repeat_clip(&on_repeat, "chr1", START, END), Some(5000));
        // clipped on the left: the piece before it ends at the repeat start, 2,500 read bases
        // and 10 reference bases away
        let left = split(
            1010,
            vec![Cigar::SoftClip(3000), Cigar::Match(2000)],
            5000,
            "chr1,501,+,500M4500S,60,0;",
        );
        assert_eq!(repeat_clip(&left, "chr1", START, END), Some(2500));
        // a piece past the repeat that comes from earlier in the read (400 bases back, e.g. a
        // tandem duplication) is not where the read resumes: the clip keeps its length rather
        // than collapsing to an estimate of nothing
        let backwards = split(
            510,
            vec![Cigar::Match(500), Cigar::SoftClip(5000)],
            5500,
            "chr1,1011,+,100S3000M2400S,60,0;",
        );
        assert_eq!(repeat_clip(&backwards, "chr1", START, END), Some(5000));
        // overlapping the primary by a few tens of bases, as aligners do, is still the rest of it
        let overlapping = split(
            510,
            vec![Cigar::Match(500), Cigar::SoftClip(5000)],
            5500,
            "chr1,1011,+,470S3000M2030S,60,0;",
        );
        assert_eq!(repeat_clip(&overlapping, "chr1", START, END), None);
    }

    #[test]
    fn molecule_id_matches_the_pieces_of_one_read_only() {
        let piece = |pos, cigar, len, sa: &str| {
            let mut rec = record(pos, cigar, &vec![b'A'; len]);
            rec.unset_unmapped();
            rec.push_aux(b"SA", Aux::String(sa)).unwrap();
            rec
        };
        // a 5.5 kb read: 500 bp primary, then a hard-clipped 3 kb supplementary further on
        let primary = piece(
            510,
            vec![Cigar::Match(500), Cigar::SoftClip(5000)],
            5500,
            "chr1,3011,+,2500S3000M,60,0;",
        );
        let supplementary = piece(
            3010,
            vec![Cigar::HardClip(2500), Cigar::Match(3000)],
            3000,
            "chr1,511,+,500M5000S,60,0;",
        );
        let id = molecule_id(&primary, "chr1");
        assert!(id.is_some());
        assert_eq!(id, molecule_id(&supplementary, "chr1"));
        // another read with the same alignment positions but split elsewhere in the read
        let other = piece(
            3010,
            vec![Cigar::HardClip(2400), Cigar::Match(3000)],
            3000,
            "chr1,511,+,500M4900S,60,0;",
        );
        assert_ne!(id, molecule_id(&other, "chr1"));
        // a read aligned in one piece has no SA tag and no id
        let mut whole = record(510, vec![Cigar::Match(500)], &[b'A'; 500]);
        whole.unset_unmapped();
        assert_eq!(molecule_id(&whole, "chr1"), None);
    }

    #[test]
    fn slices_reference_matching_repeat() {
        // 100M from 0-based 950: the repeat window is plain reference sequence
        let mut seq = vec![b'A'; 100];
        seq[50..60].copy_from_slice(b"CGCGCGCGCG"); // 0-based 1000..1010
        let rec = record(950, vec![Cigar::Match(100)], &seq);
        let out = repeat_sequence_from_alignment(&rec, START, END, 0).unwrap();
        assert_eq!(out, b"CGCGCGCGCG".to_vec());
    }

    #[test]
    fn includes_insertion_inside_the_repeat() {
        // 55M 6I 45M from 950: a 6bp insertion at 0-based 1005, inside the repeat
        let mut seq = vec![b'A'; 106];
        seq[50..55].copy_from_slice(b"CGCGC");
        seq[55..61].copy_from_slice(b"TTTTTT");
        seq[61..66].copy_from_slice(b"GCGCG");
        let rec = record(950, vec![Cigar::Match(55), Cigar::Ins(6), Cigar::Match(45)], &seq);
        let out = repeat_sequence_from_alignment(&rec, START, END, 0).unwrap();
        assert_eq!(out, b"CGCGCTTTTTTGCGCG".to_vec());
    }

    #[test]
    fn deletion_shortens_the_allele() {
        // 55M 4D 45M from 950: 4 reference bases of the repeat are missing from the read
        let mut seq = vec![b'A'; 100];
        seq[50..55].copy_from_slice(b"CGCGC");
        seq[55..61].copy_from_slice(b"GCGCGC");
        let rec = record(950, vec![Cigar::Match(55), Cigar::Del(4), Cigar::Match(45)], &seq);
        let out = repeat_sequence_from_alignment(&rec, START, END, 0).unwrap();
        assert_eq!(out, b"CGCGCG".to_vec(), "10bp repeat minus a 4bp deletion");
    }

    #[test]
    fn flank_captures_a_large_insertion_shifted_out_of_the_interval() {
        // 12bp insertion at 0-based 996, four bases before the annotated repeat start
        let mut seq = vec![b'A'; 112];
        seq[46..58].copy_from_slice(b"TTTTTTTTTTTT"); // the insertion
        seq[62..72].copy_from_slice(b"CGCGCGCGCG"); // 0-based 1000..1010
        let rec = record(950, vec![Cigar::Match(46), Cigar::Ins(12), Cigar::Match(54)], &seq);
        // without flank only the annotated interval is taken
        let tight = repeat_sequence_from_alignment(&rec, START, END, 0).unwrap();
        assert_eq!(tight, b"CGCGCGCGCG".to_vec());
        // with flank the allele grows by exactly the 12 inserted bases
        let padded = repeat_sequence_from_alignment(&rec, START, END, 30).unwrap();
        assert_eq!(padded.len(), 22);
        assert!(padded.ends_with(b"CGCGCGCGCG"));
    }

    #[test]
    fn small_flanking_insertion_is_noise_and_is_ignored() {
        // 1bp insertion at 0-based 1015, five bases past the repeat: ordinary ONT error
        let mut seq = vec![b'A'; 101];
        seq[50..60].copy_from_slice(b"CGCGCGCGCG");
        let rec = record(950, vec![Cigar::Match(65), Cigar::Ins(1), Cigar::Match(35)], &seq);
        for flank in [0, 10, 30] {
            let out = repeat_sequence_from_alignment(&rec, START, END, flank).unwrap();
            assert_eq!(out, b"CGCGCGCGCG".to_vec(), "flank {flank}");
        }
    }

    #[test]
    fn deletion_outside_the_interval_does_not_shorten_the_allele() {
        // 5bp deletion at 0-based 1012..1017, entirely past the repeat. It belongs to the
        // flank, not to the repeat, so the allele must stay at reference length.
        let mut seq = vec![b'A'; 95];
        seq[50..60].copy_from_slice(b"CGCGCGCGCG");
        let rec = record(950, vec![Cigar::Match(62), Cigar::Del(5), Cigar::Match(33)], &seq);
        for flank in [0, 10, 30] {
            let out = repeat_sequence_from_alignment(&rec, START, END, flank).unwrap();
            assert_eq!(out, b"CGCGCGCGCG".to_vec(), "flank {flank}");
        }
    }

    #[test]
    fn deletion_outside_the_interval_never_discards_the_read() {
        // a flanking deletion longer than the repeat itself must not empty the slice
        let mut seq = vec![b'A'; 88];
        seq[50..60].copy_from_slice(b"CGCGCGCGCG");
        let rec = record(950, vec![Cigar::Match(62), Cigar::Del(12), Cigar::Match(26)], &seq);
        let out = repeat_sequence_from_alignment(&rec, START, END, 30);
        assert_eq!(out, Some(b"CGCGCGCGCG".to_vec()));
    }

    #[test]
    fn rejects_a_read_clipped_near_but_outside_the_window() {
        // 900bp soft clip ending 11 bases before the repeat: the clipped bases may well be
        // the expansion the aligner refused to align through, so the read is unusable
        let seq = vec![b'A'; 1000];
        let rec = record(989, vec![Cigar::SoftClip(900), Cigar::Match(100)], &seq);
        assert!(repeat_sequence_from_alignment(&rec, START, END, 10).is_none());
        // the same read hard-clipped, as a supplementary alignment would carry it
        let rec = record(989, vec![Cigar::HardClip(900), Cigar::Match(100)], &seq[..100]);
        assert!(repeat_sequence_from_alignment(&rec, START, END, 10).is_none());
        // a short clip far from the locus is harmless
        let mut seq = vec![b'A'; 1000];
        seq[50..60].copy_from_slice(b"CGCGCGCGCG");
        let rec = record(950, vec![Cigar::Match(500), Cigar::SoftClip(500)], &seq);
        assert_eq!(
            repeat_sequence_from_alignment(&rec, START, END, 10),
            Some(b"CGCGCGCGCG".to_vec())
        );
    }

    #[test]
    fn rejects_reads_that_do_not_span() {
        let seq = vec![b'A'; 100];
        // read starts inside the padded window
        let rec = record(1005, vec![Cigar::Match(100)], &seq);
        assert!(repeat_sequence_from_alignment(&rec, START, END, 0).is_none());
        // read ends inside the window
        let rec = record(950, vec![Cigar::Match(55)], &seq[..55]);
        assert!(repeat_sequence_from_alignment(&rec, START, END, 0).is_none());
        // read is soft-clipped inside the window
        let rec = record(950, vec![Cigar::Match(55), Cigar::SoftClip(45)], &seq);
        assert!(repeat_sequence_from_alignment(&rec, START, END, 0).is_none());
    }
}

#[cfg(test)]
mod phase_set_tests {
    use super::*;
    use rust_htslib::bam::record::Record;

    /// A read with the given HP and PS tags (0 / None for an absent tag)
    fn read(hp: u8, ps: Option<u32>) -> Record {
        let mut rec = Record::new();
        if hp != 0 {
            rec.push_aux(b"HP", Aux::U8(hp)).unwrap();
        }
        if let Some(ps) = ps {
            rec.push_aux(b"PS", Aux::I32(ps as i32)).unwrap();
        }
        rec
    }

    #[test]
    fn the_main_phase_set_is_the_one_most_tagged_reads_carry() {
        let reads = [
            read(1, Some(9)),
            read(1, Some(7)),
            read(2, Some(7)),
            read(2, Some(7)),
        ];
        assert_eq!(main_phase_set(&reads), Some(7));
        // a tie goes to the lowest phase set
        assert_eq!(main_phase_set(&[read(1, Some(9)), read(2, Some(7))]), Some(7));
    }

    #[test]
    fn untagged_reads_and_reads_without_ps_do_not_count() {
        // three untagged reads in PS 9 and two tagged reads without a PS do not outvote PS 7
        let reads = [
            read(1, Some(7)),
            read(0, Some(9)),
            read(0, Some(9)),
            read(0, Some(9)),
            read(2, None),
            read(1, None),
        ];
        assert_eq!(main_phase_set(&reads), Some(7));
        assert_eq!(main_phase_set(&[read(1, None), read(2, None)]), None);
        assert_eq!(main_phase_set(&[]), None);
    }

    #[test]
    fn supplementary_and_secondary_alignments_do_not_count() {
        let mut supplementary = read(1, Some(9));
        supplementary.set_supplementary();
        let mut secondary = read(2, Some(9));
        secondary.set_secondary();
        let reads = [read(1, Some(7)), supplementary, secondary];
        assert_eq!(main_phase_set(&reads), Some(7));
    }

    #[test]
    fn reads_tagged_in_another_phase_set_count_as_untagged() {
        assert_eq!(phase_in(&read(1, Some(7)), Some(7)), 1);
        assert_eq!(phase_in(&read(2, Some(9)), Some(7)), 0);
        // no PS tag, or no main phase set: the HP tag is used as it is
        assert_eq!(phase_in(&read(2, None), Some(7)), 2);
        assert_eq!(phase_in(&read(2, Some(9)), None), 2);
        assert_eq!(phase_in(&read(0, Some(7)), Some(7)), 0);
        assert_eq!(phase_in(&read(3, Some(7)), Some(7)), 0);
    }
}
