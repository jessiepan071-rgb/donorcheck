"""Decision rules of the donor-identity check, collected in one place.

Every value is copied unchanged from the analysis scripts this package wraps:
fingerprinting from ``fp_full.py``, comparison from ``06_compare_full.py`` and
findings from ``07_findings.py`` / ``13_geo_findings.py``. Changing any of them
changes the calls, so they are constants rather than command-line options.
"""

# --- Fingerprinting (samtools) -------------------------------------------------------------------
MIN_MAPQ = 20                 # mpileup -q and view -q
MIN_BASEQ = 20                # mpileup -Q
MAX_DEPTH = 2000              # mpileup -d (per-position read cap)
EXCLUDE_FLAGS = 2308          # view -F: unmapped (4) + secondary (256) + supplementary (2048)
MT_LENGTH = 16569             # GRCh38 chrM (rCRS)
GRCH38_LENGTHS = {            # contig lengths checked in BAM headers (UCSC names, as in the panel)
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559, "chr4": 190214555, "chr5": 181538259,
    "chr6": 170805979, "chr7": 159345973, "chr8": 145138636, "chr9": 138394717, "chr10": 133797422,
    "chr11": 135086622, "chr12": 133275309, "chr13": 114364328, "chr14": 107043718, "chr15": 101991189,
    "chr16": 90338345, "chr17": 83257441, "chr18": 80373285, "chr19": 58617616, "chr20": 64444167,
    "chr21": 46709983, "chr22": 50818468, "chrX": 156040895, "chrY": 57227415, "chrM": 16569,
}

# --- Nuclear panel comparison --------------------------------------------------------------------
SITE_MIN_DEPTH = 8            # a site is compared when ref + alt reads >= 8 in both samples ...
SITE_MIN_ALT_AF = 0.3         # ... and at least one of the two has alt allele fraction >= 0.3
HOM_REF_MAX_AF = 0.05         # opposite homozygotes: one sample alt AF <= 0.05 ...
HOM_ALT_MIN_AF = 0.95         # ... the other alt AF >= 0.95
MIN_SITES = 300               # fewer compared sites: "low sites", no call
MIN_PARTNERS = 10             # baseline needs >= 10 partners with >= MIN_SITES sites
MIXED_BASELINE = 0.02         # baseline (median rate against partners) below 2%: mixed library
SAME_MAX_RATE = 0.005         # same person: opposite-homozygote rate < 0.5% ...
NULL_RATE_FRACTION = 0.5      # ... and binomial lower tail at 0.5 x the lower baseline ...
FAMILY_ALPHA = 0.05           # ... below 0.05 / (number of screened pairs)
DIFFERENT_MIN_RATE = 0.01     # different people: rate >= 1%

# --- mtDNA ---------------------------------------------------------------------------------------
MT_CALL_DEPTH = 10            # a sample calls a position at depth >= 10 ...
MT_CALL_AF = 0.9              # ... with major allele fraction >= 0.9
MT_POLY_DEPTH = 20            # a position is informative when any sample is homoplasmic
MT_POLY_AF = 0.9              # (depth >= 20, AF >= 0.9) for a non-consensus allele
MT_SAME_MIN_INFORMATIVE = 8   # same: 0 discordant at >= 8 informative positions
MT_DIFFERENT_MIN_DISCORDANT = 2
MT_ARTEFACT_WINDOWS = [       # 1-based inclusive windows excluded from the informative set
    (300, 320), (513, 525), (2610, 2625), (3105, 3110), (8465, 8475), (4925, 4935), (15440, 15450), (16180, 16195),
]

# --- Sex -----------------------------------------------------------------------------------------
SEX_MIN_READS = 20            # X + Y gametolog reads needed for a call
MALE_MIN_YFRAC = 0.15         # observed sex in the samples table (06_compare_full.py)
FEMALE_MAX_YFRAC = 0.03
Y_GENES_EXTRA = ("UTY", "ZFY", "KDM5D")   # Y gametologs besides names ending in "Y" or "Y1"
NON_GAMETOLOG = ("XIST",)
# A stated sex is reported as contradicted only by a clear call (07_findings.py)
CLEAR_MALE_MIN_YFRAC = 0.25
CLEAR_MALE_MAX_XIST = 10
CLEAR_FEMALE_MAX_YFRAC = 0.03
CLEAR_FEMALE_MIN_XIST = 20
