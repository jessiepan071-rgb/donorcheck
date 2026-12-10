"""Donor-identity audit, step 2b: stated donor structure for every fingerprinted GSM (full run + nuclear pilot), read from GEO records only.
Rules were written per series after reading every sample record (title, characteristics, source, description) and, where the
records were silent, the series summary and overall design (GEO brief text, 2026-11-04). No genetic result was looked at.
claim_donor 'GSE:<id>': equal values are stated to come from one person. claim_basis: explicit (donor/patient field or donor ID in
the title/library name) | label (distinct labels imply distinct people) | design (summary/overall design states the structure; also
cell lines, where one line = one person) | unstated (claim_donor = the GSM itself). claim_sex only when the record states it.
claim_pool: the record states several people in one library (pooled tissue, hashtag/sample-tag multiplexing, mixed cell lines).
The 24 pilot series keep the rules of 02_claims.py (outputs checked identical against pilot_claims.tsv); GSE160786 adds 33 hiPSC samples.
Each GSM is assigned to its SubSeries, except GSE227732, which is folded into its SuperSeries GSE227733 so that the DPSC/PDLSC
scRNA and bulk samples share one namespace. Decisions worth knowing:
- GSE104782: 34 samples from 10 patients (summary); P9-P42 are sample numbers, not patients, so the mapping is unstated.
- GSE130646 one biopsy (overall design); GSE282362 multi-donor muscle pooled then split into 4 aliquots; GSE260796 16 people in
  4 BD Rhapsody libraries; GSE245403 12 patients across 12 sample-tagged cartridges: all pools.
- GSE199280: ACL-YYMMDD codes are dates; the summary's 6 cases / 6 samples gives one person per sample.
- GSE278962: child IDs read from the title with leading zeros dropped (2519_05 = 2519_5); 2519_04 has library names 2518_04.
- GSE235143/GSE266476 put sex in the 'cell line' field; GSE244889 encodes sex in the title (Pa-17F, S11-P2-M50)."""
import re, pandas as pd
M = pd.read_csv("raw/audit/gsm_meta.tsv", sep="\t").fillna("")
F = pd.read_csv("raw/audit/full_samples.tsv", sep="\t")
N = pd.read_csv("raw/audit/in/nuclear_all.tsv", sep="\t", header=None)
M = M[M.gsm.isin(set(F.gsm) | set(N[0])) & (M.gse != "GSE160787")].copy()       # GSE160787 is a SuperSeries of GSE160625/GSE160786
M["gse"] = M.gse.replace({"GSE227732": "GSE227733"})                       # SubSeries folded into its SuperSeries
M = M.drop_duplicates("gsm")
KEY = re.compile(r"^(patient id|subject_id|patient|individual|donor|subjectid)$")


def field(ch, keys):
    for kv in ch.split(" | "):
        if ":" in kv and re.match(keys, kv.split(":")[0].strip().lower()): return kv.split(":", 1)[1].strip()
    return ""


def pilot(r):                                                            # 02_claims.py, unchanged
    t = r.title
    if r.gse == "GSE160786": return r.gsm
    if r.gse == "GSE299518": return "RA knee"
    if r.gse == "GSE250242": return re.match(r"(PSA\d|RA\d)", t).group(1)
    if r.gse == "GSE240061": return field(r.ch, r"^subject_id$")
    if r.gse == "GSE270642": return re.search(r"replicate\d", t).group(0)
    d = field(r.ch, KEY.pattern)
    if d and not d.startswith("Excluded"): return d
    m = re.search(r"(?i)(PSA patient \d+|RA patient \d+|RA_Patient_\d+|HC donor \d+|patient ?\d+|^P\d+)", t)
    if m: return m.group(1)
    return r.gsm


PILOT = {"GSE130977": ("explicit", "subjectid field; fibre types per subject"), "GSE143452": ("explicit", "individual field; day 3/5 x 2 replicates per person"),
         "GSE160097": ("explicit", "patient id field; SF and PB T-cell subsets per patient"),
         "GSE160786": ("label", "costal cartilage: 'individual' holds sex/age/ethnicity, three distinct cadavers (h1451/h1452/h1454)"),
         "GSE200815": ("explicit", "patient number in title"), "GSE216245": ("explicit", "patient number in title; RNA and TCR libraries"),
         "GSE217869": ("label", "P1-P11 are OA patients (diagnosis field)"), "GSE220243": ("explicit", "patient id field; cartilage and meniscus per donor"),
         "GSE229711": ("explicit", "patient id field; AF and NP per donor"), "GSE230808": ("explicit", "patient id field; AF and NP per donor"),
         "GSE234702": ("explicit", "patient number in title"), "GSE240061": ("explicit", "subject_id field; pre/post and technical replicates"),
         "GSE246416": ("explicit", "HC donor number in title"), "GSE250242": ("label", "PSA3a/PSA3b are two samples of patient 3; GEX/CSP/VDJ share cells"),
         "GSE270642": ("design", "P1/P3/P6 are passages (summary); replicate = donor"), "GSE287300": ("explicit", "patient field; three treatments per patient"),
         "GSE299518": ("design", "paper (PMID 40721606): cartilage, meniscus and synovium of one RA knee"), "GSE306288": ("explicit", "patient number in title"),
         "GSE309906": ("explicit", "individual field"), "GSE311318": ("label", "P01-P08 tumour samples (bladder cancer, non-MSK)"),
         "GSE317327": ("explicit", "donor field; Achilles and quadriceps per fetus"), "GSE324993": ("label", "HC1-3 and OA1-3; summary 3 OA patients and 3 controls"),
         "GSE338460": ("explicit", "patient number in title; first and second flare per patient"), "GSE348409": ("explicit", "donor field")}

t = lambda pat, g=1: (lambda r: re.search(pat, r.title).group(g))      # donor from title
d = lambda pat: (lambda r: re.search(pat, r.desc).group(1))            # donor from description / library name
f = lambda keys: (lambda r: field(r.ch, keys))
c = lambda name: (lambda r: name)
G = lambda r: r.gsm
TITLE = lambda r: r.title.split(" (")[0].strip()
CL = "cell line"                                                         # note stem for non-primary series
RULES = {  # gse: (donor function, basis, note)
    "GSE104782": (G, "unstated", "34 samples from 10 OA patients (summary); P9-P42 are sample numbers, not patients; mapping not stated"),
    "GSE122873": (TITLE, "label", "FSHD1.1/1.2, FSHD2.1/2.2, CTRL.1/2: distinct patients (sex differs within FSHD1); cultured myocytes"),
    "GSE128357": (c("hPSC line"), "design", f"{CL}: neuromuscular organoids from one hPSC line (not named); organoid pools within one line"),
    "GSE130646": (c("biopsy"), "design", "overall design: four samples from a single vastus lateralis biopsy"),
    "GSE149209": (f(r"^cell line$"), "design", f"{CL}: GCT tumour-derived line; edited clones and passages of one line"),
    "GSE152805": (d(r"(\d{3})$"), "explicit", "library codes SY-/OA-oLT-/OA-MT- carry the donor number; summary: matched tissues, n=3"),
    "GSE153066": (TITLE, "label", "CTL1-8 and IDD1-8"), "GSE155527": (TITLE, "label", "OA, OA2, OA3, PVNS1-5"),
    "GSE160625": (c("hiPSC line"), "design", f"{CL}: time course of one hiPSC line (not named; bulk SubSeries GSE160786 used ATCC, BJFF, Stan)"),
    "GSE160756": (G, "unstated", "3 NP, 2 CEP, 2 AF samples; donors not stated (NP_1 aged 18, the rest aged 31)"),
    "GSE161500": (t(r"^(PsA-\d+)"), "explicit", "PsA patient ID in title"),
    "GSE165722": (G, "design", "summary: 8 individuals, one sample each"),
    "GSE165874": (lambda r: field(r.ch, r"^cell line$").replace(", ", "+"), "design", f"{CL}: iPSC lines NA18855/NA18856/NA19160 (HapMap donors); bulk technical replicates"),
    "GSE169454": (TITLE, "label", "normal1-3 (allograft donors) and OA1-4"),
    "GSE176308": (G, "unstated", "end-stage painful, early painful, early non-painful fibroblasts; whether the two early sites share a patient is not stated"),
    "GSE176361": (t(r"^(OA\d+)"), "explicit", "OA117/OA440 donor codes in title; cultured synovial fibroblasts, mock/CHIKV"),
    "GSE179135": (TITLE, "label", "C1-6 controls and M1-3 microtia, distinct ages"),
    "GSE184118": (t(r"_(L\d+)$"), "label", "L numbers are tumour samples, each with its own age/sex; L75 is a fetal femur"),
    "GSE189916": (t(r"^(Neonatal|Adult)"), "design", "summary: three IVDs of one neonate; one IVD of one adult cadaver (Adult IVD 1-3 are three samples of it)"),
    "GSE196150": (lambda r: re.match(r"RA ?\d+", r.title).group(0).replace(" ", ""), "explicit", "RA patient number in title; RA134 blood and synovium"),
    "GSE196678": (t(r"^[CD](\d)"), "label", "C = lateral, D = medial plateau; same number and age = same knee"),
    "GSE197267": (TITLE, "label", "Father, Mother and Proband are a family trio (proband = child of both); two unrelated controls; PBMC"),
    "GSE199280": (G, "design", "summary: 6 cases (3 injured, 3 healthy), 6 samples; ACL-YYMMDD codes are dates; 201112-L/-R share a date code"),
    "GSE199866": (c("individual"), "design", "summary: degenerating and non-degenerating discs of the same individual"),
    "GSE201396": (TITLE, "label", "IDD 1-5, distinct age/sex"),
    "GSE208248": (t(r"cells ?-(\d)"), "label", "stem cells -1/-2 and their differentiated counterparts; numbers may be replicates of one source; cultured"),
    "GSE209948": (t(r"^h(\d+W[AB]?)"), "design", "summary: 4 fetuses; 18-week knee joint and meniscus from one fetus; 12WA/12WB two fetuses"),
    "GSE210750": (t(r"^([A-Z]+\d)"), "label", "TGCT1_1/1_2 etc. are two samples of one tumour"),
    "GSE214544": (t(r"(Sample \d)"), "label", "Sample n pre/post exercise (and deep-seq) per subject"),
    "GSE216578": (TITLE, "label", "talus 1-5; summary: five volunteers"),
    "GSE216651": (G, "design", "summary: 4 healthy donors and 5 OA patients = 9 samples, one per person"),
    "GSE216914": (t(r"^(PSA\d)"), "label", "GEX/CSP/VDJ libraries share cells"),
    "GSE217870": (t(r"^(CDC\d+)"), "explicit", "CDC donor code in title; digestion conditions and replicates per donor"),
    "GSE227733": (t(r"^(DPSC|PDLSC)"), "design", "DPSC and PDLSC cultures; fibroblast/osteoblast bulk samples derived from them; donor(s) not stated, DPSC and PDLSC may share one"),
    "GSE228953": (lambda r: "_".join(re.search(r"(PsA|RA) patient (ST\d+)", r.title).groups()), "label", "patient STn numbered within PsA and RA separately"),
    "GSE230195": (c("H9"), "design", f"{CL}: hESC H9 and its WISP3-KO derivative"),
    "GSE233666": (G, "design", "summary: four IDD patients; replicates differ in age"),
    "GSE235143": (t(r"^(Control_\d|PAD_\d)"), "label", "PAD_n.1/n.2 two samples of patient n; sex given in the 'cell line' field"),
    "GSE241505": (TITLE, "label", "T-OPLL-1..6 and Control-1..4; cultured mesenchymal cells"),
    "GSE242040": (TITLE, "label", "Hu numbers; cultured CEP cells (bulk RNA-seq)"),
    "GSE243929": (t(r"-(\d{4})"), "design", f"{CL}: hCiLB lines induced from the parental cells of the same number (1013 adipose MSC, 0721 dermal fibroblast)"),
    "GSE244889": (G, "label", "codes carry age and sex (Pa-17F, S11-P2-M50); all distinct"),
    "GSE245403": (t(r"(cartridge_\d+)"), "design", "BD Rhapsody sample-tag multiplexing: 12 patients x 2 time points across 12 cartridges; RNA and AbSeq libraries share cells"),
    "GSE247675": (lambda r: re.match(r"ARLA\d+(and\d+)?", r.title).group(0).replace("and", "+ARLA"), "explicit", "ARLA patient codes in title"),
    "GSE248453": (t(r"^(DK\d)"), "label", "DK1-8"),
    "GSE250243": (t(r"^(PSA\d)"), "label", "GEX/CSP/VDJ share cells; PSA5 may be the same patient as GSE250242 PSA5 (same group)"),
    "GSE250414": (G, "design", "overall design: three POP patients and one control"),
    "GSE251686": (G, "unstated", "mild/severe degeneration replicates 1-3; overall design: NP from discectomy patients, mapping not stated"),
    "GSE253198": (lambda r: r.title.split()[0], "label", "KneeOA_*BMIn and HealthyDonorn"),
    "GSE255460": (t(r"^(C\d|OA\d)"), "label", "OAn-1/OAn-2 = non-weight-bearing / weight-bearing cartilage of patient n"),
    "GSE255677": (t(r"^(\d+wk)"), "label", "20wk outer ear + nose of one fetus; 22wk 'Sample 2' outer ear + epiglottis of another"),
    "GSE260657": (TITLE, "label", "athero_human_1-15 (carotid plaque, non-MSK)"),
    "GSE260796": (G, "design", "overall design: 4 HC, 6 ACPA- and 6 ACPA+ patients (16 people) in 4 BD Rhapsody libraries"),
    "GSE260926": (t(r"^(E\d+)"), "design", "summary: two fetal timepoints (E59 may be the fetus in GSE267139)"),
    "GSE261282": (c("hFOB 1.19"), "design", f"{CL}: hFOB 1.19"), "GSE261283": (c("hFOB 1.19"), "design", f"{CL}: hFOB 1.19; 'pool' = sgRNA pool, not people"),
    "GSE261806": (c("NHAC-kn"), "design", f"{CL}: commercial normal knee articular chondrocytes (one lot), reprogramming time course"),
    "GSE266476": (lambda r: "PTA patient" if "laser exposure" in r.title else "knee injury patient", "design", "before/after laser exposure of one patient; sex given in the 'cell line' field"),
    "GSE266852": (TITLE, "label", "HC, RA and SLE numbered separately; PBMC"),
    "GSE267139": (lambda r: "H9" if "PSC" in r.title else "E59 fetus", "design", f"{CL} H9 for PSC cartilage; E59 epiphysis and growth plate of one fetal femur (may be the E59 fetus in GSE260926)"),
    "GSE267819": (t(r"^(LFH\d)"), "label", "LFH1-3; summary: three patients"),
    "GSE271018": (t(r"^(\w+),"), "label", "HC1-3 and DSS1-6"),
    "GSE276142": (c("ATCC-BYS0110"), "design", f"{CL}: iPSC ATCC-BYS0110 and its organoids"),
    "GSE277637": (f(r"^genotype$"), "design", f"{CL}: iPSC lines (WT CB CD34, DMD1, DMD2, DMD WiCell) and their muscle organoids"),
    "GSE278962": (lambda r: re.sub(r"_0+(\d)", r"_\1", re.match(r"\d{4}_\d+", r.title).group(0)), "explicit", "child study ID in title, leading zero dropped; blood/SF/tissue per child"),
    "GSE278968": (d(r"_(\d+)$"), "label", "ctrl/TGFb pairs share the donor code 25/29/31 in library names; cultured fibroblasts"),
    "GSE279838": (t(r"(HC_A\d|RA_A\d)"), "label", "HC_A1/3/5 and RA_A2/4/6"),
    "GSE280537": (t(r"(Sample \d+)"), "label", "Sample numbers, distinct age/sex"),
    "GSE282362": (c("pool"), "design", "overall design: muscle from multiple donors pooled, homogenized and split into 4 aliquots"),
    "GSE283080": (G, "label", "four OA synovia (inflammatory 1-2, fibrotic 1-2)"),
    "GSE283877": (c("TMOi001-A-14"), "design", f"{CL}: iPSC TMOi001-A-14 (cord blood, ACAN reporter)"),
    "GSE284482": (t(r"; (PAD[-\w]*?\d); "), "design", "summary: muscle specimens pooled before nuclei isolation (20 PAD and 12 PAD-CKD patients across 5 libraries)"),
    "GSE285276": (f(r"^cell line$"), "design", f"{CL}: iPSC lines CS0007iCTR-n5 and CS83iCTR-22n1"),
    "GSE287342": (t(r"^(ID\d+)"), "explicit", "ID and donor code in title; biopsy tissue and derived cultured cells per donor"),
    "GSE288581": (t(r"^(?:SF|PB)?(HC\d+|\d+(?:-\d+)?)_"), "explicit", "patient code (73-4, 74, 76, 81, HCxxxx) in title; SF/PB and GEX/TCR per patient"),
    "GSE294277": (f(KEY.pattern), "explicit", "patient field (FAI/OA patient #n); FAI and OA numbered separately"),
    "GSE290411": (G, "design", "overall design: four cystic-change samples from SIONFH patients"),
    "GSE293514": (t(r"^(.*?)(?: Rescue with METTL3)? human myoblast"), "design", f"{CL}: immortalized myoblast lines; METTL3 KO and rescue share a line (parent not named)"),
    "GSE306729": (c("USC-4"), "design", f"{CL}: urine stem cell line USC-4"),
    "GSE307297": (t(r"from (\w+) patient"), "label", "Control, CTD and RA numbered separately (lung, non-MSK)"),
    "GSE308887": (t(r"^(S\d+)"), "label", "S1-S11 (library OX numbers), distinct age/sex"),
    "GSE311084": (TITLE, "label", "A-01..A-08"),
    "GSE315144": (G, "unstated", "RA-FLS cultures; donor(s) not stated (possibly one line)"),
    "GSE316376": (G, "unstated", "meniscus-on-chip: engineered synovium, fat, meniscus explant and syMSCs; donors of each component not stated, likely several per library"),
    "GSE316957": (TITLE, "label", "steroid ONFH sample1-2, hip OA sample1-3"),
    "GSE317068": (t(r"Patient (RRx_\d+)"), "explicit", "patient ID in title; sites, digestions and sorted fractions per patient"),
    "GSE317456": (G, "unstated", "unstimulated/stimulated CD4 multiome for an eRA vs rRA comparison; patients per library and pooling not stated"),
    "GSE317588": (TITLE, "label", "KBD1-6"),
    "GSE326793": (t(r"^([A-Z]+\d+)"), "label", "RUN1-3 are repeat libraries of one tumour"),
    "GSE327337": (G, "unstated", "control and pressure/tension-side PDL at day 3 and 7; whether sides/days share a patient is not stated"),
    "GSE328951": (d(r"donor_(\d)"), "explicit", "library names give donor_1/2/3 (codes 61/95/96); cultured fetal finger fibroblasts"),
    "GSE329169": (c("HCASMC"), "design", f"{CL}: HCASMC (non-MSK)"),
    "GSE335819": (lambda r: r.title.replace(" #", ""), "label", "IBM, NM, ASyS, DM and Ctrl numbered separately"),
    "GSE344804": (lambda r: field(r.ch, r"^batch$").replace(", ", "+"), "explicit", "each VASA-seq plate holds cells of the two donors in the batch field"),
    "GSE348451": (t(r" - (\w+)$"), "explicit", "description: hvsyn019, hvsyn021 and psab05 pooled across 8 sublibraries, then demultiplexed"),
    "GSE94599": (G, "unstated", "single-cell-derived PDL clones G13/G16/G23/G48; donor(s) not stated; the same clones are in GSE94600"),
    "GSE94600": (G, "unstated", "single-cell-derived PDL clones G13/G16/G23/G48; donor(s) not stated; the same clones are in GSE94599"),
}


def mixed(r):  # series with sample-level structure that does not fit one rule
    g, ti = r.gse, r.title
    if g == "GSE142045":
        if re.match(r"ESI-017|hESDC", ti): return "ESI-017", "design", f"{CL}: hES line ESI-017; hESDC chondrocytes assumed derived from it (only hES line in series)"
        if ti.startswith("hBM"): return r.gsm, "unstated", "bone-marrow MSC; donor not stated"
        return r.gsm, "label", "fetal 7 wk, fetal 17 wk, 5 y and 19 y chondrocytes: distinct people by age"
    if g == "GSE143753":
        stage = re.match(r"(CS\d+)", ti).group(1)
        if stage in ("CS15", "CS22", "CS23"): return r.gsm, "unstated", f"two samples at {stage}; same or different embryo not stated"
        return r.gsm, "label", "only sample at its Carnegie stage: a distinct embryo"
    if g == "GSE147457":
        if "H9" in r.ch: return "H9", "design", f"{CL}: hPSC H9 PAX7-GFP myogenic cultures"
        return re.search(r"(AP\d+)", ti).group(1), "label", "AP numbers are specimen IDs, one per developmental age"
    if g == "GSE149201":
        if ti.startswith("P-"): return ti, "explicit", "patient tumour ID in title"
        return re.match(r"Im-GCT-\d+", ti).group(0), "design", f"xenograft of tumour-derived {CL} in mice (mouse cells expected); M numbers are mice"
    if g == "GSE160786":
        if field(r.ch, r"^cell line$"): return field(r.ch, r"^cell line$"), "design", f"{CL}: hiPSC line from foreskin fibroblasts; differentiation stages"
        return pilot(r), *PILOT[g]
    if g == "GSE218974":
        return ti, "design", f"hashtag-multiplexed mix of RMS {CL}s / PDX cultures ({ti}); 397 and 403 both contain Rh4 and KFR"
    if g == "GSE234040":
        if ti[:3] in ("GP_", "PE_"): return ti[:2] + " 17 wk", "label", "tissue 10X and barcode library of one sample (17 wk long bone); GP and PE may be one fetus"
        if "Aging" in ti or ti == "NonunionTissue": return r.gsm, "label", "adult samples with distinct age/sex"
        return r.gsm, "unstated", "fetal SSC samples (sites/sorted fractions); fetus(es) not stated"
    if g == "GSE288785":
        if "PCS-100-012" in r.ch: return "HASMC PCS-100-012", "design", f"{CL}: HASMC ATCC PCS-100-012 (non-MSK); DM and AdipoB"
        return "AAA 49", "label", "AAA patient VSMC (library 49-DM / 49-AdipoB)"
    raise KeyError(g)


def claim(r):
    if r.gse == "GSE348409" and pilot(r) == r.gsm: return r.gsm, "unstated", "donor field 'Excluded from final data'"
    if r.gse in PILOT and r.gse != "GSE160786": return pilot(r), *PILOT[r.gse]
    if r.gse in RULES:
        fn, basis, note = RULES[r.gse]
        return fn(r), basis, note
    return mixed(r)


M[["claim_donor", "claim_basis", "claim_note"]] = M.apply(lambda r: pd.Series(claim(r)), axis=1)
M["claim_donor"] = M.claim_donor.astype(str)
pm = M.gse.isin(PILOT)
M.loc[pm, "claim_donor"] = M.loc[pm, "claim_donor"].str.replace(r"(?i)patient[ _]?", "P", regex=True)  # pilot normalisation
un = M.claim_basis == "unstated"
assert (M.claim_donor[un] == M.gsm[un]).all()
M.loc[un, "claim_note"] = "donor not stated, claim_donor = GSM; " + M.loc[un, "claim_note"]
M["claim_donor"] = M.gse + ":" + M.claim_donor

# sex: stated fields, then series that state it elsewhere
SX = {"male": "M", "female": "F", "m": "M", "f": "F"}
M["claim_sex"] = M.ch.map(lambda s: field(s, r"^(sex|gender|patient gender)$").lower()).map(SX).fillna("")
pick = lambda g, s: M.loc[M.gse == g, s]
M.loc[M.gse == "GSE160786", "claim_sex"] = pick("GSE160786", "ch").str.extract(r"individual: (male|female)")[0].map(SX).fillna("")
for g in ("GSE235143", "GSE266476"): M.loc[M.gse == g, "claim_sex"] = pick(g, "ch").map(lambda s: field(s, r"^cell line$").lower()).map(SX).fillna("")
M.loc[M.gse == "GSE197267", "claim_sex"] = pick("GSE197267", "ch").str.extract(r"clone/replicate: (male|female)")[0].map(SX).fillna("")
M.loc[M.gse == "GSE244889", "claim_sex"] = pick("GSE244889", "title").str.extract(r"-\d+([MF])|-([MF])\d+").bfill(axis=1)[0].fillna("")

# pools stated in the records
POOLGSE = {"GSE245403", "GSE260796", "GSE282362", "GSE284482", "GSE218974", "GSE344804", "GSE348451"}
M["claim_pool"] = M.gse.isin(POOLGSE) | M.gsm.isin(["GSM9469382", "GSM9469383", "GSM9255052"]) \
    | ((M.gse == "GSE165874") & M.ch.str.contains("cell line: NA\\d+, ")) | ((M.gse == "GSE247675") & M.title.str.contains("and"))
M.loc[M.gsm == "GSM9255052", "claim_note"] += "; S5 (OX14) was loaded with OX13, a female donor, and demultiplexed by SNPs"
M.loc[M.gsm.isin(["GSM9469382", "GSM9469383"]), "claim_note"] += "; pooled sample of DEV16135 and DEV16171"
M.loc[(M.gse == "GSE165874") & M.claim_pool, "claim_note"] += "; single-cell GEM well pools several iPSC lines"
M.loc[M.gsm.isin(["GSM8558913", "GSM8558914"]), "claim_note"] += "; library names say 2518_04, title says 2519_04 (2518_4 tissue exists)"
cols = ["gse", "gsm", "title", "claim_donor", "claim_basis", "claim_sex", "claim_pool", "claim_note"]
M[cols].sort_values(["gse", "gsm"]).to_csv("raw/audit/full_claims.tsv", sep="\t", index=False)

P = pd.read_csv("raw/audit/pilot_claims.tsv", sep="\t").fillna("")  # regression: pilot outputs unchanged
X = P.merge(M, on="gsm", suffixes=("_p", ""))
bad = X[(X.claim_donor_p != X.claim_donor) | (X.claim_sex_p != X.claim_sex) | (X.claim_pool_p != X.claim_pool)]
assert len(X) == len(P) and bad.empty, bad[["gsm", "claim_donor_p", "claim_donor", "claim_sex_p", "claim_sex"]]
S = M.groupby("gse").agg(samples=("gsm", "size"), donors=("claim_donor", "nunique"), sex=("claim_sex", lambda x: (x != "").sum()),
                         pools=("claim_pool", "sum"))
S = S.join(pd.crosstab(M.gse, M.claim_basis)).fillna(0).astype(int)
print(S.to_string()); print(len(M), "GSMs,", M.gse.nunique(), "series;", M.claim_basis.value_counts().to_dict())
