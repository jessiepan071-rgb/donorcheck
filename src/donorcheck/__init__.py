"""donorcheck: genetic donor-identity check for sequencing libraries.

fingerprint  reads -> allele counts at a fixed 155,237-SNP panel, chrM base counts and sex-locus read counts
compare      fingerprints -> per-sample sex and calibration, per-pair nuclear and mtDNA identity calls
report       calls + what the record states (donor, sex, pools) -> flagged pairs and samples per group
"""
__version__ = "0.1.0"
