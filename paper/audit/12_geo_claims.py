"""Donor-identity audit of a random sample of human single-cell GEO series, step 12: the stated donor structure of every
target GSM, read from GEO records only (titles, characteristics, source, description) and, where the sample records were
silent, from the series summary and overall design (GEO brief text, 2026-11-07). No genetic result was looked at.
Same conventions as scripts/audit/02b_claims_full.py (the musculoskeletal run):
claim_donor 'GSE:<id>' - equal values are stated to come from one person; claim_basis explicit (a donor/patient field or a
donor code in the title, library name or description) | label (distinct labels imply distinct people) | design (the summary
or overall design states the structure; also cell lines, where one line counts as one person) | unstated (claim_donor = the
GSM itself and claim_note says so). claim_sex only when a record states it. claim_pool True when one GSM holds several
people (pooled tissue, hashtag/sample-tag/CellPlex multiplexing, mixed lines, chimeric marrow, allograft tissue).
sample_type: primary_tissue | primary_culture | cell_line (incl. ESC/iPSC and immortalised lines) | organoid |
xenograft_or_mixed_species | other.
Rules are written per series after reading every sample record. Donor rules are given as a small DSL (see spec()):
G = the GSM (unstated), T = the whole title, =X = one constant donor, t:<re> = group 1 of a title regex,
f:<re> = a characteristics field whose key matches, d:<re> = group 1 of a description regex. Traps handled:
- passage / population-doubling / plate numbers are not people (GSE119807 PDL 38-71, GSE181839 P0 vs >P130, GSE183689
  passage 25-30, GSE204928 and GSE248543 passages, GSE135076 p1-p6 plates, GSE296693 lots);
- 'individual' and 'cell line' fields that hold demographics or sex (GSE110727, GSE186128, GSE242526);
- an excluded sample is kept with its own label and noted (GSE157789 C2 '- Excluded', GSE305139 B12D2 'in final_analysis
  FALSE'); no characteristics field holds an 'Excluded' donor value in this sample;
- technical and library replicates, several tissues or time points of one person (GSE103154, GSE163314, GSE171899,
  GSE214607, GSE225158, GSE234209, GSE237070, GSE254435, GSE284015, GSE301351, GSE310542);
- tumour and matched normal, and donor-derived organoids, stay the same donor (GSE141946 tumour/GBO, GSE217956
  organoid/parental tumour, GSE222300, GSE186520, GSE305281 polyp/adjacent endometrium);
- isogenic edits, clones and gene-corrected derivatives of one line are one person (GSE115257, GSE149331, GSE190726,
  GSE198234 PiZZ syngeneic set, GSE281622 Mut/iCtrl, GSE235866 RP13-1A/1B/1C, GSE271619 GIC39/GIC39R, GSE120796 MCF10A
  family, GSE181839 HEp3 derivatives, GSE253036 MDA-MB-231/D3H2LN).
Series-level decisions worth knowing:
- GSE116222: letters A/B/C are repeat experiments, not people; the inflamed and non-inflamed samples of a letter are one
  UC patient and the healthy sample of that letter is a different person.
- GSE218170: the description states BD2 and BD3 are the same donor sampled at two body parts.
- GSE214607, GSE155850, GSE174609, GSE220468, GSE305281: the summary states the pairing (decidua/villi, myeloid/
  keratinocyte, pre/post treatment, CBMNC/HUVEC/ECFC of one subject, polyp/adjacent endometrium).
- Pools: GSE103111 (patients #1-5 and #6-9), GSE117450 and GSE123604 and GSE136148 and GSE188639 (cell-line mixtures),
  GSE124885 (BALF of five patients mixed), GSE121380 and GSE229379 and GSE164403 and GSE186433 (several donors per
  library), GSE158704 (fetal pools with hashing), GSE182861 and GSE248693 and GSE265753 and GSE273781 and GSE255687
  (hashtag/sample-tag/CellPlex/SNP-demultiplexed pools), GSE223808 ('pooled samples'), GSE242346 (giaSC = guide cells plus
  another person's UC-MSC), GSE296693 (HUVEC lots, each at least three donors), GSE305305 (post-transplant chimeric
  marrow), GSE225652 (cardiac allograft: donor heart and recipient), GSE126321/GSE109535/GSE197452/GSE244572 (mixtures),
  GSE128639 (HTO-multiplexed bone marrow), GSE158291 ('male PTC patients', plural), GSE104858 (cancer cells cultured with
  another patient's MSC).
- Commercial primary-cell products with a named lot or catalogue number count as one stated source (GSE236057 Lonza NHA);
  plain 'HUVEC', 'HPAEC' or 'primary neutrophil' without a code stays unstated.
- GSE297720: the titles and the library descriptions disagree on which sorted population each bulk sample is, so the
  sorted samples stay unstated.
"""
import re, pandas as pd

M = pd.read_csv("raw/audit/geo/gsm_meta.tsv", sep="\t").fillna("")
F = pd.read_csv("raw/audit/geo/full_samples.tsv", sep="\t")
FG = dict(zip(F.gsm, F.gse))
M = M[M.gsm.isin(FG)].copy()
M = M[M.gse == M.gsm.map(FG)].drop_duplicates("gsm")       # 27 GSMs sit in two series; keep the one the target set names
KEY = re.compile(r"^(patient id|patient id #|patient|individual|donor|donor id|subject|subject id|subject #|subject_id"
                 r"|donorid|donor code|donor/line|patient number|patient id \(anonymised lab code\)|sample number)$")


def field(ch, keys):
    for kv in ch.split(" | "):
        if ":" in kv and re.match(keys, kv.split(":")[0].strip().lower()): return kv.split(":", 1)[1].strip()
    return ""


def spec(s):                                                # donor DSL -> function of the row
    if s == "G": return lambda r: r.gsm
    if s == "T": return lambda r: r.title.split(" (")[0].strip()
    if s.startswith("="): return lambda r, v=s[1:]: v
    if s.startswith("t:"): return lambda r, p=s[2:]: (re.search(p, r.title).group(1) if re.search(p, r.title) else r.gsm)
    if s.startswith("f:"): return lambda r, p=s[2:]: (field(r.ch, p) or r.gsm)
    if s.startswith("d:"): return lambda r, p=s[2:]: (re.search(p, r.desc).group(1) if re.search(p, r.desc) else r.gsm)
    raise ValueError(s)


PT, PC, CL, OR, XG, OT = "primary_tissue", "primary_culture", "cell_line", "organoid", "xenograft_or_mixed_species", "other"
L = "line"                                                   # note stem for cell-line series
# gse: (donor spec, basis, sample_type, note)
R = {
 "GSE101061": ("t:^(Huh\\d)", "design", CL, f"{L}s Huh6 and Huh7, STRAP knockout and control clones"),
 "GSE101341": ("G", "unstated", PC, "CD14+ and CD34+ haematopoietic cells infected with HCMV in vitro; donor(s) not stated"),
 "GSE102139": ("f:^cell line$", "design", CL, f"{L}s: two hiPSC-derived NPC lines (A and B), duplicates per day"),
 "GSE103111": ("f:^patient id$", "explicit", PC, "patient id field: fibrocytes and CAFs pooled from ESCC patients #1-5 and #6-9"),
 "GSE103154": ("f:^individual$", "explicit", PT, "individual field (Adult1/Adult2); crypt, villus and mixed fractions per person"),
 "GSE104858": ("f:^patient id #$", "explicit", PC, "patient id # field; cultured lung cancer cells, passages differ; 'mscs isolated from' names the MSC donor"),
 "GSE104869": ("=501Mel", "design", CL, f"{L}: melanoma 501Mel, vemurafenib/resistance conditions"),
 "GSE107073": ("f:^cell line$", "design", CL, f"{L}s: the MEF2C-inducible AML line and OCI-AML2"),
 "GSE108291": ("G", "unstated", OR, "ES-cell-derived kidney organoids (day 25); line and donor not stated"),
 "GSE109037": ("G", "unstated", PT, "adult testis preparations coded 17-1 to 17-11; donors not stated"),
 "GSE109535": ("G", "unstated", OT, "freeze-thaw method paper: a HEK293/HUVEC/K562 cell mixture and Tcm/cTfh T cells; donors not stated"),
 "GSE110727": ("MIX", "explicit", PT, "individual field (Fetal 1-3, Adult 1-6) with age and sex; cytoplasmic and nuclear fractions of one person; the two SH-SY5Y libraries are a cell line"),
 "GSE113168":("=hESC line", "design", CL, f"{L}: four sorted substates (GATA6/SSEA3) of one hESC line, line not named"),
 "GSE114374": ("T", "label", PT, "Human_HC_1/2 and Human_UC_1/2 colon"),
 "GSE114397": ("=HMLE", "design", CL, f"{L}: HMLE mammary cells, TGFbeta- and Zeb1-induced EMT"),
 "GSE114462": ("=MCF7", "design", CL, f"{L}: MCF7 parental, subclones and strains (clone/strain fields), bortezomib time course"),
 "GSE115097": ("=TE-7", "design", CL, f"{L}: TE-7, IL-33 constructs; clone numbers are subclones of the line"),
 "GSE115257": ("=INS C96R iPSC", "design", CL, f"{L}: iPSC of a neonatal diabetes patient and its CRISPR-corrected isogenic line (one person)"),
 "GSE115469": ("t:^(Patient \\d)", "explicit", PT, "patient number in title; total liver homogenate"),
 "GSE115578": ("=Hs578T", "design", CL, f"{L}: Hs578T, empty-vector and TET1-KO single clones"),
 "GSE115937": ("G", "unstated", PC, "foreskin keratinocytes, three plates per condition; donor(s) not stated"),
 "GSE116141": ("f:^subject id$", "explicit", PT, "subject id field (blood and oral mucosa per subject); six bulk samples give no subject id"),
 "GSE116222": ("MIX", "design", PT, "letters A/B/C are three repeat experiments: the inflamed and non-inflamed samples of a letter are one UC patient, the healthy sample a different person"),
 "GSE116621": ("MIX", "explicit", PT, "PJ030 core and margin are one patient; TS543 is a glioma line"),
 "GSE117131": ("f:^subject #$", "explicit", PT, "subject # field (human donor #1/#2), two libraries per donor"),
 "GSE117450": ("=cell line mixture", "design", CL, f"{L}s: benchmark mixtures of lung adenocarcinoma lines; every library pools several lines"),
 "GSE117480": ("f:^cell line$", "design", CL, f"{L}s CH1 and SKOV3, shRNA knockdowns"),
 "GSE117620": ("=TB98", "design", CL, f"{L}: anaplastic astrocytoma TB98 at passage 5, resveratrol doses"),
 "GSE117824": ("t:^10x\\.(\\w+)", "label", PT, "MPN sample codes in title with age, sex and diagnosis; MF01 and MF05 are both female, 54, and may be one patient"),
 "GSE118127": ("f:^patient id$", "explicit", PT, "patient id field (P0-P9); ovarian stroma and follicles per patient"),
 "GSE119139": ("G", "unstated", PC, "T cells sorted by division state; donor not stated"),
 "GSE119428": ("MIX", "design", OT, "method paper: a breast cancer xenograft, PBMC and Jurkat libraries resampled"),
 "GSE119450": ("t:^(D\\d)", "label", PC, "D1/D2 donors; CROP-seq CD8 T cells, 10x and ReAmp libraries share cells"),
 "GSE119455": ("=MCF7", "design", CL, f"{L}: MCF7 oestrogen time course (plate columns)"),
 "GSE119562": ("t:donor (\\d)", "label", PT, "spleen and blood NK cells of donor 1-3 (same number = one person)"),
 "GSE119767": ("G", "unstated", PC, "summary: non-tumour lung from three anonymous patients; ATII cells, infection conditions; mapping not stated"),
 "GSE119807": ("=HCA2", "design", CL, f"{L}: HCA2 fibroblasts; PDL 38/48/71 are population doublings, not people"),
 "GSE119859": ("=HPDE", "design", CL, f"{L}: HPDE single-cell clones 71 (wild type) and 9 (ARID1A KO)"),
 "GSE120386": ("t:^LC_(\\d)", "label", PC, "LC_1-6 are skin donors (summary: donors 4-6 for Drop-seq); ChIP and RNA per donor"),
 "GSE120446": ("MIX", "label", PT, "letters are bone-marrow donors; C1/Ck/C2 and S1/Sk1/S2/Sk2 are replicates of donors C and S"),
 "GSE120506": ("t:^(Infant\\d)", "label", PT, "Infant1/Infant2 testis, two libraries each"),
 "GSE120796": ("=MCF10A", "design", CL, f"{L}: MCF10A and the MCF10AT1k/MCF10CA1h/MCF10CA1a lines derived from it (one person)"),
 "GSE121380": ("f:^patient origin$", "explicit", PT, "patient origin field lists the FA codes pooled into each library"),
 "GSE121477": ("MIX", "design", CL, f"{L}s HT1080 (fibrosarcoma) and NHDF (dermal fibroblasts), mono- and co-culture"),
 "GSE121699": ("G", "unstated", PT, "summary: three CHB and three healthy fetal hearts; sample-to-fetus mapping not stated"),
 "GSE122031": ("=A549", "design", CL, f"{L}: A549 influenza infection"),
 "GSE122041": ("=SK-MEL-5", "design", CL, f"{L}: isogenic single-cell clones SC01/SC07/SC10 of SK-MEL-5"),
 "GSE123405": ("t:^(DGM-\\d+)", "explicit", PT, "DGM donor code in title with age, sex and ethnicity"),
 "GSE123604": ("MIX", "design", CL, f"{L}s MCF7, Hs 343.T, hMEC-hTERT and Namalwa: pure samples and 32 defined mixtures"),
 "GSE124885": ("=BALF 5 patients", "design", PT, "overall design: BALF of five patients mixed before sorting; GEX and TCR/BCR libraries share cells"),
 "GSE125300": ("G", "unstated", PT, "six MII oocytes from IVF patients (three young, three >=40); donors not stated"),
 "GSE125969": ("T", "label", PT, "EPN tumour numbers"),
 "GSE125970": ("G", "unstated", PT, "six intestinal samples with ages 49-67; three share age 67 and donor identity is not stated"),
 "GSE126042": ("G", "unstated", OT, "HSV-1 infection (mock, wild type, dICP0) with sorted ICP4 fractions; cells and donor not stated"),
 "GSE126085": ("f:^donor id$", "explicit", PC, "donor id field; monocytes and M-CSF day 3/6 per donor"),
 "GSE126321": ("f:^cell line$", "design", CL, f"{L}s GM12878 and GM18502 lymphoblastoid lines and their mixture"),
 "GSE128639": ("G", "unstated", PT, "CITE-seq of bone-marrow mononuclear cells with HTO multiplexing and a multiplexed bulk library; donors not stated"),
 "GSE128822": ("t:^(T\\d+)_", "label", PT, "tumour codes T111-T148; ICOS-positive and -negative fractions per tumour"),
 "GSE128890": ("G", "unstated", PT, "one subcutaneous adipose sample (female, 31 years)"),
 "GSE129007": ("G", "unstated", PC, "CAR-T cells from a healthy donor, unstimulated and Raji-stimulated; donor not stated"),
 "GSE130075": ("G", "unstated", OR, "iPSC-derived liver organoids and posterior foregut; line and donor not stated"),
 "GSE130420": ("=H9", "design", CL, f"{L}: H9 hESC and its H9-bCat-dN90 derivative, differentiation replicates"),
 "GSE130784": ("MIX", "design", OT, "split-pool method paper: cell-line mixtures (Jurkat/Nalm-6, K562/SK-MEL-2) and PBMC from a donor"),
 "GSE130888": ("T", "design", PT, "summary: 3 normal peritoneum, 6 short-term and 4 long-term PD patients, one sample each"),
 "GSE131668": ("G", "unstated", OT, "mitosis- and post-mitosis-enriched input and eIF4G IP libraries; cells and donor not stated"),
 "GSE131778": ("t:^rca(\\d)", "label", PT, "rca1-4 are right coronary arteries of transplant patients; -1/-2/-3 are libraries of one artery"),
 "GSE131841": ("G", "unstated", OR, "hPSC-derived kidney organoids in vitro and after transplantation; line not stated"),
 "GSE131882": ("T", "label", PT, "control and diabetes samples 1-3, each with age, sex and renal pathology"),
 "GSE132396": ("t:^(LS\\d+)", "explicit", PT, "LS patient code; presentation ALL and relapse AML of the same patient"),
 "GSE132672": ("MIX", "design", OR, "donorid field holds the stem-cell line (H28126, H1, WTC10, H2B); samples labelled 1323_4/13234 name no line in the record"),
 "GSE132758": ("G", "unstated", XG, "human grafts (hESC- or fetal-derived) recovered from rat brains; source per graft not stated"),
 "GSE134048": ("=HEK293T", "design", CL, f"{L}: HEK293T, TFAM CRISPR clones"),
 "GSE134144": ("t:^([^_]+)", "label", PT, "testis samples by age (7-14 years, transgender adults); _rep1/_rep2 are libraries of one person"),
 "GSE134577": ("T", "label", PT, "CSF samples HC9-HC17, MCI3-MCI7, AD6-AD9"),
 "GSE135076": ("=hESC line", "design", CL, f"{L}: hESC line and its ZnT8-KO derivative (line not named); p1-p6 are plates"),
 "GSE135202": ("t:^(CS\\d+)", "label", PT, "Carnegie stages CS10-CS15; the two CS13 dorsal-aorta libraries are treated as one embryo"),
 "GSE135595": ("G", "unstated", CL, "hiPSC-cardiomyocytes with microRNA or HOPX constructs; parental line not named"),
 "GSE136148": ("=cell line mixture", "design", CL, f"{L}s: a three-line mixture and its bulk counterpart"),
 "GSE136314": ("f:^donor/line$", "design", OR, f"{L}s: commercial iPSC lines Alstem (AS) and Thermofisher (ThF); kidney organoid days 0-32"),
 "GSE137539": ("T", "label", PT, "three neutrophil samples with distinct codes"),
 "GSE137877": ("G", "unstated", OR, "individual cerebral organoids at 12/18/24 weeks; line and donor not stated"),
 "GSE138720": ("t:Pt(\\d)", "explicit", PT, "patient number in title; CD8 PBL and TIL per patient"),
 "GSE138979": ("MIX", "unstated", OT, "HLHS study: iPSC lines from PBMC, fetal ventricle endothelium, and iPSC-CM co-cultured with endothelial cells; lines and donors not stated"),
 "GSE139534": ("t:^(LAM|Healthy)", "design", PT, "summary: one LAM patient and one age/sex-matched control (n=1 each); rep1/rep2 are libraries"),
 "GSE140956": ("=170118A", "design", PT, "all libraries are from patient 170118A (58 years): normal and EMPD scrotal skin, four each"),
 "GSE141636": ("MIX", "design", "MIXT", f"{L}: SY5Y_BR6 and the entrectinib-resistant ER lines grown as mouse xenografts"),
 "GSE141665": ("T", "label", PT, "HD4_HD5 is one library of two healthy donors; HD6 is a third"),
 "GSE141834": ("=A1-2", "design", CL, f"{L}: A1-2 breast cancer cells, dexamethasone time course"),
 "GSE141946": ("MIX", "explicit", "MIXT", "UP patient code in title; tumour and the glioblastoma organoids grown from it are one patient; UP-8165C and UP-8165PV are two sites of UP-8165"),
 "GSE143148": ("G", "unstated", PC, "HUVEC cultures at passage 2 (RNA-seq, ChIP-seq, scRNA-seq); donor(s) not stated"),
 "GSE143704": ("t:^(hu\\d+)", "explicit", PT, "hu donor code in title with age, sex and muscle"),
 "GSE143880": ("=HEK293T", "design", CL, f"{L}: HEK 293T-Cas9 with RNA scaffolds"),
 "GSE145843": ("t:^D(\\d+)Pr", "explicit", PT, "organ-donor code D17/D27/D35; peripheral and transition zone per donor"),
 "GSE145859": ("=H1", "design", CL, f"{L}: H1 hESC haematopoietic differentiation day 0-6"),
 "GSE145928": ("t:^(BPH\\d+)", "label", PT, "BPH patient codes 327/340/342"),
 "GSE146314": ("=E3 clone", "design", PC, "a single clone (E3) of a primary colon cancer culture with lentiviral constructs"),
 "GSE146981": ("t:^((?:ca|cc|dd|ipf)\\d+)", "label", PT, "donor codes ca/cc/dd (donors) and ipf (IPF explants); d/p/t suffixes are distal, proximal airway and trachea of one lung"),
 "GSE146990": ("G", "unstated", CL, "iPSC-derived pulmonary neuroendocrine cells, two differentiation replicates; line not named"),
 "GSE147397": ("f:^donor$", "explicit", PT, "donor field (healthy donor 1-4)"),
 "GSE147506": ("f:^cell line$", "design", CL, f"{L}s IMR90 and BT549, MYC and SF3A3 constructs"),
 "GSE149100": ("t:^donor_(\\d+)", "explicit", PT, "donor code in title; CD31-positive and -negative fractions of the macular choroid per donor"),
 "GSE149280": ("=WM989", "design", CL, f"{L}: WM989 melanoma, sorted high/low populations"),
 "GSE149331": ("=ACM patient hiPSC", "design", CL, f"{L}: hiPSC of one arrhythmogenic cardiomyopathy patient and its PKP2-reverted isogenic control"),
 "GSE149512": ("t:^(LZ\\d+)", "label", PT, "LZ sample codes with age and diagnosis"),
 "GSE149651": ("T", "label", PC, "cultured endometrial MSC M1-M3 and S1-S3 with ages; S1 and S3 are both 49"),
 "GSE151117": ("MIX", "design", "MIXT", f"{L}s: HUES8 hESC- and iPSC-derived islets, transplanted into mice or kept in vitro"),
 "GSE151878": ("=hESC line", "design", CL, f"{L}: hESC-derived cardiomyocytes with SARS-CoV-2 pseudovirus; the macrophage source in the co-culture is not stated"),
 "GSE152246": ("=HCI-009", "design", XG, "PDX HCI-009 (TNBC) in NOD scid gamma mice; 3939-3946 are mice"),
 "GSE152500": ("=BU3", "design", CL, f"{L}: BU3 ABCA3:GFP iPSC, day 31 sorted fractions in triplicate"),
 "GSE152656": ("=RUES2-STAG", "design", CL, f"{L}: RUES2-STAG hESC with ABCA3:GFP and SFTPC-tdTomato reporters, triplicate differentiations"),
 "GSE152657": ("G", "unstated", CL, "day 33 reporter iPSC/hESC sorted fractions; the record is a SuperSeries entry and names no line"),
 "GSE153216": ("f:^cell line$", "design", CL, f"{L}s: patient-derived breast epithelial lines KTB6/22/34/39, vector and HRAS V12"),
 "GSE153835": ("f:^donor$", "explicit", PC, "donor field (D1689/D1690); monocyte-derived dendritic cells, MVA-infected and uninfected"),
 "GSE153935": ("t:^Donor (\\d+)", "explicit", PT, "donor number in title; tumour and non-involved lung per donor"),
 "GSE155488": ("t:^(\\w+?\\d+):", "label", PT, "sample codes HFA/HA/OPK with age (fetal to 62 years)"),
 "GSE155850": ("MIX", "design", PT, "overall design: myeloid cells and keratinocytes sort-purified from the same two healthy and two HS skin samples; the myeloid libraries carry codes NL15/NL16/HS17/HS22"),
 "GSE155953": ("=CRC patient", "design", PT, "summary: ascites of one colorectal cancer patient before and after chemotherapy, mechanical and enzymatic preparations"),
 "GSE156405": ("MIX", "label", PT, "sample codes P1-P5 and VM/LiM/LuM/PM; the PBMC library with the same code is the same patient"),
 "GSE156441": ("T", "label", PT, "Con1-3 and DBA patients by mutation (RPS19, RPL5, RPL11)"),
 "GSE157321": ("t:^Exp(\\d+)", "label", PC, "mobilised CD34+ cells; Exp103 and Exp120 are separate experiments and A/B are technical replicates; donors not stated"),
 "GSE157789": ("t:^(\\w+?\\d+)_", "label", PT, "well codes A1-G12 per patient with clinical group and sex; C2 is marked '- Excluded' in the title and kept with its own label"),
 "GSE158291": ("T", "label", PT, "three libraries: male PTC patients, female PTC patients and goiters (the records name patients in the plural, so each library pools people)"),
 "GSE158704": ("MIX", "label", PT, "fetal epithelium/stromal sample pools 1-4 with hashing antibody libraries; the post-conceptual-weeks field lists the fetuses in each pool; A1-A9 are Visium slides"),
 "GSE158795": ("G", "unstated", PC, "CD34+ HSPC with shLUC or shERG in two experiments; donor(s) not stated"),
 "GSE158926": ("MIX", "label", PT, "granuloma annulare patients 1-5 before and after tofacitinib and healthy controls (bulk), plus separately numbered single-cell samples; whether a bulk and a single-cell number share a person is not stated"),
 "GSE159812": ("f:^patient id$", "explicit", PT, "patient id field; parenchyma and lateral ventricle (choroid plexus) nuclei per patient"),
 "GSE160471": ("G", "unstated", PT, "one human cerebellar-nuclei sample (three-species comparison)"),
 "GSE160674": ("f:^donor code$", "explicit", PC, "donor code field; large- and small-airway ALI cultures per donor"),
 "GSE161263": ("=H9", "design", OR, f"{L}: H9 hESC-derived lung organoids; the HTO tags separate differentiation replicates of the same line"),
 "GSE161470": ("T", "label", PT, "Control1-4 and HF left ventricle with sex, age and race"),
 "GSE163018": ("t:^(\\S+) -", "design", OR, f"{L}s 13234, H28126 and H1; cortical organoids at 9-24 weeks and vitamin A conditions"),
 "GSE163083": ("t:^(P\\d+)_", "explicit", PT, "SCID-X1 patient code; scRNA and scATAC of one marrow"),
 "GSE163278": ("d:^(\\w+) \\|", "label", PT, "healthy donor, MGUS and myeloma marrow numbered separately (library codes hd/mgus/mm)"),
 "GSE163314": ("t:^Patient (\\d+)", "explicit", PT, "patient number in title; colon and blood per patient"),
 "GSE164026": ("T", "label", PC, "cultured cardiac interstitial cells LVAD1, LVAD2 and a neonatal donor"),
 "GSE164268": ("=H1", "design", OR, f"{L}: H1 hESC with inducible NEUROD1; blood-vessel organoids"),
 "GSE164403": ("MIX", "explicit", "MIXT", "patient number field; lacrimal gland tissue and organoids, some libraries pooling patients 2 & 3 or 7 & 8"),
 "GSE166638": ("f:^donor$", "explicit", PT, "donor field: PT is the intracerebral-haemorrhage patient followed over days; 0-3 are the follow-up blood donors"),
 "GSE167492": ("t:^(\\w+?\\d)_", "label", PT, "NS1-NS3 and AD1-AD2 prefrontal cortex with sex and age; SOX9-positive and -negative fractions of one person"),
 "GSE167924": ("=H9", "design", CL, f"{L}: H9 hESC, naive trophoblast conversion"),
 "GSE167960": ("t:^Sample (\\d+)", "label", PT, "glioma sample numbers with sex and WHO grade"),
 "GSE168405": ("f:^patient id \\(anonymised lab code\\)$", "explicit", OR, "patient id field; endometrial assembloids of each patient, undifferentiated and differentiated"),
 "GSE168522": ("t:^Sample (\\d+)", "label", PT, "PBMC sample numbers with age and AD status"),
 "GSE168537": ("G", "unstated", PT, "gastric cancer tumour, blood and peritoneal CD45+ cells; whether they come from one patient is not stated"),
 "GSE169062": ("t:^([A-Za-z]+\\d)", "label", PT, "Klinefelter1/2 and Infertile1/2 testis; _rep1/_rep2 are libraries of one person"),
 "GSE169396": ("t:-(S\\d)$", "label", PT, "femoral-head samples S1-S4 with sex and age"),
 "GSE171768": ("=H1 (WA01)", "design", CL, f"{L}: H1/WA01 hESC-derived trophoblast at 20% and 5% oxygen"),
 "GSE171899": ("t:^Sample_(\\d+)", "explicit", PT, "sample number in title; tumour and adjacent normal tissue of one patient"),
 "GSE173252": ("T", "label", PT, "healthy dermis 1-3, Skoog's fascia 1-3 and Dupuytren's tissue 1-3 (n=3 each); whether a dermis and a fascia sample share a person is not stated"),
 "GSE174431": ("MIX", "explicit", PT, "Pt4-Pt6 metastatic breast cancer (Lin+ and Lin- fractions of one patient) and two normal PBMC"),
 "GSE174609": ("MIX", "design", PT, "overall design: 4 healthy controls and paired pre- and post-treatment samples of 4 periodontitis patients, so Pre n and Post n are one patient"),
 "GSE175785": ("t:^(SMZL\\d)", "label", PT, "SMZL1-3 spleen with sex and age"),
 "GSE175817": ("T", "label", PT, "Acne Donor 1-6, lesional and non-lesional skin"),
 "GSE176294": ("=THP-1", "design", CL, f"{L}: THP-1 infected with M. paratuberculosis"),
 "GSE176342": ("T", "label", PT, "Wilms tumours WT3SC/WT4SC/WT5SC, all male, distinct ages"),
 "GSE178454": ("t:(H[FM]\\d)P?_", "label", PT, "pituitary codes HF1-HF3 and HM1-HM3 with sex, age and PMI; HF1P is pulverised tissue of HF1 (snATAC, snRNA and multiome of one person)"),
 "GSE181839": ("=HEp3", "design", CL, f"{L}: T-HEp3, THEP and DHEP are tumorigenic and dormant derivatives of the HEp3 line; P0 and >P130 are passages"),
 "GSE182694": ("MIX", "design", CL, f"{L}s: breast cancer cell lines; MCF7s1r1/s1r2/s2 are replicates of MCF7 and the '-Treated' libraries are the same lines"),
 "GSE182861": ("MIX", "label", PT, "CTCL codes MF/SZ and controls HC/HB; HC1and2, HC3and4, SZ29_MF25 and HB1_2_3 are hashtag-multiplexed libraries of several people"),
 "GSE183689": ("=HEK 293T", "design", CL, f"{L}: HEK 293T at passage 25-30, dissociation time course"),
 "GSE183974": ("t:_Hum(\\d+)_", "label", PT, "bronchoalveolar lavage codes Hum3-Hum12 with age, sex and COPD status"),
 "GSE185687": ("t:^(healthy|SQT1)", "design", CL, f"{L}s: a healthy and a short-QT-syndrome-1 hiPSC line differentiated to cardiomyocytes"),
 "GSE186128": ("MIX", "design", CL, f"{L}s: SEES1-7 hESC (SE5 = SEES5 and its DNMT3A/3B double knockout) and the iPSC lines ADSC, EDOM, BJ and 2B; the gender field is the line's sex"),
 "GSE186433": ("f:^sample number$", "explicit", PT, "sample number field; corneal layers per donor; sample 07+08 is a pooled limbus library of a male and a female donor"),
 "GSE186520": ("t:^(S\\d+)", "explicit", PT, "patient code in title; bladder tumour and matched healthy bladder of one person"),
 "GSE187877": ("=H9", "design", OR, f"{L}: H9-derived cerebral organoids; 1706/1805/0802 are batches, 1/2 replicates"),
 "GSE188531": ("MIX", "label", "MIXT", "knee cartilage ACa01/02/07/08 with sex; the skin fibroblast clones 1-4 and the skin exome come from one female donor"),
 "GSE188541": ("G", "unstated", OR, "iPSC-derived liver organoids on chips and a plate control; line and donor not stated"),
 "GSE188639": ("f:^cell line background$", "design", CL, f"{L}s K562 and HEK293; the 'Mixed cell' libraries hold both"),
 "GSE189141": ("f:^donor$", "explicit", PC, "donor field (TX1241/TX1242); B cells at four days after EBV infection, GEX and ATAC"),
 "GSE189939": ("t:^(GTE\\d+)", "label", PT, "ependymoma codes GTE001-GTE012 with sex and age"),
 "GSE190517": ("=HEL", "design", CL, f"{L}: HEL (JAK2 V617F), inhibitor-persistent derivatives"),
 "GSE190726": ("=hiPSC line", "design", CL, f"{L}: TYK2-KO hiPSC lines and the non-edited parental line (one person; line not named)"),
 "GSE190870": ("f:^donor$", "explicit", PT, "donor field (patient_1-8, case differs); primary tumour and lymph-node metastasis, GEX, VDJ and Visium per patient"),
 "GSE191041": ("T", "label", PT, "bronchial and nasal epithelium numbered separately; whether a bronchial and a nasal sample share a donor is not stated"),
 "GSE191204": ("MIX", "design", "MIXT", f"{L}s: S2-VP10 and PANC-1 pancreatic lines and the patient-derived organoid PDO#1, in vitro and as xenografts"),
 "GSE192722": ("t:^(Don1|Pt1|Pt2|FP1)", "label", PT, "ovarian follicle samples Don1 (several follicles of one donor), Pt1, Pt2 and FP1 (GEX and ATAC)"),
 "GSE193148": ("=PGP1", "design", CL, f"{L}: PGP1 iPSC-derived endothelium and neurons, mono- and co-culture of the same line"),
 "GSE195709": ("MIX", "label", "MIXT", "rhabdomyosarcoma: primary patient samples 20082-29806, the RD cell line with LARRY barcodes, and MAST/MSK patient-derived xenografts"),
 "GSE196676": ("f:^individual$", "explicit", PT, "individual field (ITP patient 1-4, healthy control 1-4) with sex and age"),
 "GSE196799": ("G", "unstated", CL, "hiPSC-derived endothelial cells in 3D, two experiments; line not stated"),
 "GSE196825": ("G", "unstated", PC, "placental macrophage preparations (hpm_E and hpm_F codes), GBS-infected and control; donors not stated"),
 "GSE197036": ("f:^donor id$", "explicit", PT, "donor id field; CMVpos1 and CMVpos5 share two libraries (P1, P5)"),
 "GSE197452": ("MIX", "design", OT, "sequencing-method paper: PBMC, a PBMC mixture and a Perturb-seq cell line, each on two platforms"),
 "GSE197956": ("G", "unstated", PC, "HUVEC and HVSMC cultures with LINC00607 knockdown; donor(s) not stated"),
 "GSE198234": ("MIX", "design", CL, f"{L}s: PiZZ1 (MM/MZ/ZZ syngeneic set), PiZZ6 and PiZZ100 iPSC-derived hepatocytes; the corrected lines are the same person as the parental one"),
 "GSE200743": ("t:^(KD\\d+|FC\\d+)", "label", PT, "Kawasaki disease and febrile control codes"),
 "GSE200896": ("=COVID patient", "design", PT, "summary: longitudinal PBMC of one patient after convalescent-plasma transfusion (days 54-61)"),
 "GSE203441": ("=MCF-7", "design", CL, f"{L}: MCF-7 with GPR81 knockdown, lactate or glucose"),
 "GSE204876": ("=T8ML-1", "design", CL, f"{L}: T8ML-1 with DNMT3A mutants"),
 "GSE204928": ("t:^Patient (\\d+)", "explicit", PC, "patient number in title; cultured c-kit+ cardiac stromal cells, passages 5-15"),
 "GSE207679": ("t:^(MF\\d|SS\\d)", "label", PT, "CTCL blood samples MF1-MF3 and SS1-SS4; GEX and VDJ libraries share cells"),
 "GSE210376": ("=WTC-11", "design", CL, f"{L}: WTC-11 hiPSC-cardiomyocytes; the multiplexing capture separates constructs of the same line"),
 "GSE212944": ("t:^(HTPC\\d)", "label", PC, "cultured testicular peritubular cells HTPC1 and HTPC2, with and without serum"),
 "GSE213597": ("G", "unstated", PC, "CD34+ cells, CUT&RUN for ETV6 and IgG; donor not stated"),
 "GSE213849": ("MIX", "DIS", PT, "skin T cells of healthy controls, atopic dermatitis and prurigo nodularis patients, numbered within each group"),
 "GSE214607": ("MIX", "design", PT, "overall design: decidua and villi with the same number come from one patient; normal pregnancy and recurrent miscarriage numbered separately"),
 "GSE215653": ("=LNCaP", "design", CL, f"{L}: LNCaP with enzalutamide"),
 "GSE216489": ("f:^individual$", "explicit", PT, "individual field; P1.1 is a further capture reaction of patient P1; mRNA and ADT libraries share cells"),
 "GSE217256": ("=HEK293T", "design", CL, f"{L}: HEK293T, m6A CUT&Tag and input"),
 "GSE217542": ("=UCLA1", "design", CL, f"{L}: UCLA1 hESC, control and TET1 catalytic-domain knockout clones through germ-cell differentiation"),
 "GSE217956": ("MIX", "explicit", "MIXT", "BLCa patient code; the organoid and the parental tumour are one person"),
 "GSE218170": ("MIX", "explicit", PT, "skin codes EH/BD/cSCC with age and diagnosis; the description states BD2 and BD3 are the same donor at two body parts"),
 "GSE219248": ("=Young-2", "design", PT, "all libraries are donor Young-2: BMMC, HSPC and HSC fractions with mRNA, ATAC and mtDNA"),
 "GSE220468": ("MIX", "design", "MIXT", "overall design: cord-blood mononuclear cells, HUVEC and CB-ECFC of the same individual"),
 "GSE221254": ("=WI-38", "design", CL, f"{L}: WI-38 fibroblasts (female), etoposide-induced senescence and verteporfin"),
 "GSE222300": ("MIX", "design", PT, "summary: two patients, one MSI-high rectal cancer (tumour and adjacent normal) and one POLE-mutant sigmoid cancer"),
 "GSE222649": ("t:_(\\d+)$", "label", PC, "ovarian cancer ascites cells of patient n, treated ex vivo with IgG4 or bexmarilimab"),
 "GSE222676": ("=IMR90", "design", CL, f"{L}: IMR90, ABCA1 knockout and bleomycin-induced senescence"),
 "GSE223490": ("=HA1ER", "design", CL, f"{L}: HA1ER clone F12; GEX, HTO and barcode libraries of one sample"),
 "GSE223808": ("=pooled RCC patients", "label", PT, "the titles say 'pooled samples'; the number of kidney cancer patients per library is not stated"),
 "GSE223848": ("f:^cell line$", "design", CL, f"{L}s KLE and SuSa, release time course"),
 "GSE224327": ("t:^(PT\\d)", "label", PT, "cervical cancer samples PT1-PT6 with age"),
 "GSE224727": ("MIX", "label", "MIXT", "glioma slice cultures TB6181-TB6545 with sex and location, and the TS543 neurosphere line (hashtag and transcriptome libraries)"),
 "GSE225158": ("f:^subject$", "explicit", PT, "subject field; caudate and putamen of one person, with sex, age and toxicology"),
 "GSE225423": ("=MCF7", "design", CL, f"{L}: MCF7 wild type and TDP2 knockout, oestrogen"),
 "GSE225652": ("f:^patient id$", "explicit", PT, "patient id field (P136/P170/P182) for cardiac allograft biopsies; donor and recipient sex are given separately, so each library holds two people"),
 "GSE225808": ("=K562", "design", CL, f"{L}: K562 with TAF15 CRISPRi, Ribo-seq and total RNA"),
 "GSE226572": ("t:^(D\\d+)_", "label", PC, "SAVI donors D34/D38/D39; IFN-beta stimulation time course, 0h and 0h_2 replicates"),
 "GSE227508": ("t:^(D\\d+\\w?)_p0", "label", PC, "bronchial epithelial donors D65Q, D66Q and D2R at ALI; normoxia and hypoxia"),
 "GSE227872": ("G", "unstated", XG, "mouse mammary gland after oestrogen and flame-retardant exposure (ovariectomised mice); no human donor"),
 "GSE228127": ("G", "unstated", XG, "CAR T cells recovered from JR rhabdomyosarcoma xenografts; the PBMC donor is not stated"),
 "GSE229379": ("f:^patient id$", "explicit", PT, "patient id field lists the four AGC patients multiplexed into each GEX/TCR library"),
 "GSE229578": ("G", "unstated", OR, "synthetic embryoid models from naive PSC at days 4, 6 and 8; line not stated"),
 "GSE229901": ("MIX", "design", "MIXT", f"{L}: H1 hESC-derived neural stem cells with serial oncogenic edits, and the tumours they form in mice"),
 "GSE230647": ("G", "unstated", CL, "iPSC-derived neural cultures (iCoMoNSC) with inducible TDP-43; line not stated"),
 "GSE230689": ("f:^donor$", "explicit", PT, "donor field (HD1-HD5); plasma-cell populations A, B and D per donor"),
 "GSE231319": ("=H9", "design", OR, f"{L}: H9 hESC cortical assembloids; the CMO tags separate pieces of the same line"),
 "GSE231638": ("MIX", "design", XG, f"{L}s: IMR90-derived control iPSC and the APPV717I clones C20 and C30 (two clones of one patient line), grafted into mouse brain"),
 "GSE234209": ("f:^individual$", "explicit", PT, "individual field (P1/P2); stomach, blood, ascites and pleural fluid before and after PD-1 antibody"),
 "GSE234417": ("=WI-38", "design", CL, f"{L}: WI-38 with irradiation and the STING inhibitor H151"),
 "GSE234743": ("MIX", "explicit", "MIXT", "AML patient code; the _xeno libraries are the same patient's cells recovered from mice"),
 "GSE235866": ("MIX", "design", OR, f"{L}s: retinal organoids of patient clones RP13-1A/1B/1C (one patient), RP13-2 and WT3; the Cas9- libraries are isogenic controls of the same clone"),
 "GSE236057": ("=NHA (Lonza CC-2565)", "design", PC, "commercial normal human astrocytes, Lonza lot CC-2565; CROP-seq sublibraries"),
 "GSE236939": ("=Calu-3", "design", CL, f"{L}: Calu-3 sorted by ACE2 and TIG1"),
 "GSE237070": ("f:^subject$", "explicit", PT, "subject field (patient 7-10); osteosarcoma, adjacent tissue and lymph node per patient"),
 "GSE237280": ("=FSPS13.B", "design", CL, f"{L}: FSPS13.B hiPSC, pancreatic progenitors with dexamethasone"),
 "GSE238274": ("=Line#2", "design", OR, f"{L}: the Neurog3ER-inducible ileal organoid line #2, induction day 1-6"),
 "GSE239283": ("t:^((?:non)?PSC_\\d+)", "label", OR, "cholangiocyte organoids of PSC patients 4-9 and non-PSC donors 2-5 at passage 3, vehicle and IL17A"),
 "GSE241468": ("MIX", "label", PT, "normal lung by sex, smoking status and subject number (subject1-4 within each group); GEX and ATAC per subject"),
 "GSE242346": ("MIX", "label", PC, "guide cells of individuals 1-4 and UC-MSC of persons 1-2; the giaSC libraries combine one person's guide cells with another's UC-MSC"),
 "GSE242526": ("MIX", "label", "MIXT", "bone-marrow stromal donors 1-3 (ages 8-18) with their organoids, and the NCRM NL5 hiPSC line; iPSC/sclerotome/chondrospheroid replicates are the line"),
 "GSE242790": ("f:^individual$", "explicit", PT, "individual field (patient 1-8); brain and blood before and after CAR T treatment"),
 "GSE242997": ("f:^subject id$", "explicit", PC, "subject id field (Donor 1/2); CD4 cells infected with HIV in vitro, four latency-reversing agents, RNA and ATAC"),
 "GSE244433": ("T", "label", PT, "low-grade glioma samples with age and genotype (all female)"),
 "GSE244485": ("=A549-ACE2", "design", CL, f"{L}: A549-ACE2, SARS-CoV-2 infected, bystander and mock"),
 "GSE244572": ("MIX", "label", "MIXT", "RPE lines 318/319/322 and iPSC lines 82/88/255, several libraries pooling two lines, plus cultured RPE of donors 2-4"),
 "GSE245859": ("T", "label", PC, "cultured keratinocytes of two healthy controls and patients 2 and 3 with KRT1 variants"),
 "GSE247368": ("t:_(C\\d|T\\d)-", "label", OR, "cortical organoids of control lines C1-C3 and TSC2 lines T1-T3, two libraries each"),
 "GSE247901": ("=CV1", "design", PT, "all libraries are subject CV1 (GEX, ADT, HTO, BCR, TCR) on two sequencers; the HTO tags separate time points of one person"),
 "GSE248543": ("t:^(GS\\.\\d+)", "explicit", PC, "glioblastoma stem-cell cultures GS.0865 and GS.0906; p1-p16 are passages"),
 "GSE248693": ("MIX", "label", PT, "cirrhosis samples CNAG_117 and CNAG_118; the two CellPlex libraries each pool six samples"),
 "GSE249058": ("MIX", "design", "MIXT", f"{L}: KYSE30-Luc-GFP in vitro and recovered from mouse lung metastases"),
 "GSE249525": ("T", "label", PT, "CD8 T cells of SJS/TEN patients 1-2 and healthy individuals 1-2"),
 "GSE250130": ("t:, ([^,]+), rep", "label", PT, "endometrial aspirates by luteal-phase group (LH3-LH11, LH7_PGT) and RIF, numbered within group"),
 "GSE251956": ("=HeLa", "design", CL, f"{L}: HeLa PIK3CA clones (RM1-RM12 are clones of the line)"),
 "GSE252287": ("f:^cell line$", "design", CL, f"{L}s CAL27 and HSC3, doxycycline-induced MUC1-C"),
 "GSE252490": ("t:^(T2-\\d)", "label", PT, "laryngeal cancer samples T2-2 to T2-4"),
 "GSE253036": ("MIX", "design", CL, f"{L}s: MDA-MB-231 and its D3H2LN derivative (one person) with JAG1 edits, and dermal lymphatic endothelial cells of an unstated donor"),
 "GSE254435": ("t:donor (\\d)", "explicit", PT, "donor number in title; blood and lymph-node fine-needle aspirate per donor"),
 "GSE254888": ("=HeLa", "design", CL, f"{L}: HeLa transfected with RPS27AP5 or RPS27A"),
 "GSE255567": ("=H9", "design", OR, f"{L}: H9 hESC cortical organoids, CHD7 wild type and two knockout clones"),
 "GSE255687": ("MIX", "label", PT, "each library pools lung (L) and bone-marrow (BM) HSPC samples of several donors, coded in the title"),
 "GSE255766": ("=MCF-7", "design", CL, f"{L}: MCF-7 (the tissue field says Colon); JT36-JT38 with hashtag oligo libraries"),
 "GSE256405": ("MIX", "design", "MIXT", f"{L}: HeLa spheroids, and colorectal organoid HCM-SANG-0270-C20 co-cultured with CAF whose donor is not stated"),
 "GSE260551": ("=A673", "design", XG, f"{L}: A673 Ewing sarcoma flank tumours in nude mice, CD45-negative fraction"),
 "GSE260600": ("G", "unstated", PC, "human pulmonary arterial endothelial cells under flow and pressure; donor(s) not stated"),
 "GSE260995": ("=H9", "design", CL, f"{L}: H9 hESC in primed and naive states"),
 "GSE261450": ("t:^(BCH_\\d+)", "explicit", PC, "Diamond-Blackfan anaemia patient codes BCH_002 (RPL35A) and BCH_008 (RPS19); GFP control and GATA1 transgene per patient"),
 "GSE261917": ("t:^(\\w+? ?\\d)", "label", PT, "lymph nodes: reactive 1-3, follicular lymphoma 1-3 and CLL 1-3; CD45+ and CD45- fractions of one person"),
 "GSE262092": ("G", "unstated", PC, "bone-marrow MSC transfected with WNT1 or empty vector, two duplicates per group (codes B58-B63); donor(s) not stated"),
 "GSE262751": ("t:Donor([A-E])", "explicit", PT, "donor letter in title; thymic epithelial populations per donor, with sex, age and trisomy 21 status"),
 "GSE264445": ("=WIBR3", "design", CL, f"{L}: WIBR3 hESC, naive to primed time course"),
 "GSE264508": ("T", "label", PT, "skin sample codes SC/HJ/HSK/PHC, localized scleroderma and healthy"),
 "GSE264573": ("t:(HMP\\d+)", "explicit", PT, "prostate biopsy codes HMP22-HMP24; HMP23A and HMP23B are two primary-tumour biopsies of HMP23"),
 "GSE265753": ("f:^samples \\(multiplexed\\)$", "explicit", PT, "the 'samples (multiplexed)' field lists the KHS subjects in each BD Rhapsody sample-tag set"),
 "GSE265839": ("G", "unstated", PC, "primary neutrophils with fibroblast-conditioned medium or control; donor(s) not stated"),
 "GSE267108": ("t:^([a-z]+)_", "label", PT, "patient name in the title; cDNA and hashing (oligo) libraries share cells"),
 "GSE267340": ("T", "label", PT, "placenta GDMM1, GDMM2, GDMMINS and CONTROL"),
 "GSE269521": ("=Panc-1", "design", CL, f"{L}: Panc-1, control and acid-adapted"),
 "GSE270431": ("f:^cell line$", "design", CL, f"{L}s H1975, HCC827 and HL60 with NKX2-1 knockdown"),
 "GSE271619": ("t:GIC(\\d+)", "design", XG, "patient-derived glioma initiating cells GIC39 and GIC67 in mice; GIC39R/GIC67R are the recurrent lines of the same patient"),
 "GSE273781": ("f:^genotype$", "explicit", PT, "the genotype field lists the PAM participants pooled into each library (demultiplexed by genotype)"),
 "GSE274133": ("G", "unstated", CL, "hESC-derived endoderm time course (batch 2); line not stated"),
 "GSE274264": ("t:^(patient \\d)", "explicit", PC, "cadaveric islets of patients 1-4, infected with coxsackievirus B3 or poly(I:C); patient 4 processed separately"),
 "GSE274635": ("=RD", "design", CL, f"{L}: RD rhabdomyosarcoma with MYOD1 or MYOD1 L122R"),
 "GSE275070": ("t:^((?:Healthy|PCD) Subject \\d)", "label", PC, "airway cells of healthy subjects 1-6 and PCD subjects 2-3"),
 "GSE275995": ("MIX", "design", CL, f"{L}s SK-N-SH, CLB-Ma, STA-NB-8 and STA-NB-10 (the _EV/_WWTR1/_YAP1 suffixes are constructs of the same line)"),
 "GSE276915": ("G", "unstated", PC, "primary hepatic stellate cells: four quiescent preparations and plated cells at passages 1 and 3; donors not stated"),
 "GSE277797": ("t:^(\\w+\\d)", "label", PT, "nasal mucosa HC1/HC2 and sinonasal carcinoma CA5/CA8; GEX and ATAC per sample"),
 "GSE278452": ("T", "label", PT, "meningioma Primary01-06 and Recurrent01-08; whether a primary and a recurrent sample share a patient is not stated"),
 "GSE279958": ("=HES3 Mixl1:GFP", "design", CL, f"{L}: HES3 Mixl1:GFP micropatterns, BMP4/CHIR/Activin"),
 "GSE280402": ("t:subj(\\d+)", "explicit", PT, "subject number in title; whole blood of T2D patients and controls, with sex"),
 "GSE281096": ("T", "label", PT, "atypical fibroxanthoma AFX1-3 and pleomorphic dermal sarcoma PDS1-2; PDS_excision is an excision specimen of one PDS patient (which one is not stated)"),
 "GSE281148": ("t:^(FNA\\d+)", "label", PT, "tuberculous lymphadenitis aspirates FNA0-FNA28; the _m libraries are replicates of the same aspirate"),
 "GSE281622": ("=DEE-13 patient iPSC", "design", OR, f"{L}: assembloids of a DEE-13 patient line (Mut) and its CRISPR-corrected control (iCtrl), one person"),
 "GSE282400": ("G", "unstated", PC, "B cells infected with wild-type or Sp140L-knockout virus; donor not stated"),
 "GSE283543": ("G", "unstated", OT, "skin equivalents from a mixed culture (2D, 3D_ED, 3D_EDV); donors not stated"),
 "GSE284015": ("t:_(P\\d+)_", "explicit", PT, "patient code in title; intestine and blood CD8 T cells, RNA and TCR libraries (intestinal acute GVHD after allogeneic transplantation)"),
 "GSE285379": ("G", "unstated", PC, "human HSPC, TET2-mutant and wild type, and their myeloid progeny; donor(s) not stated"),
 "GSE285642": ("=healthy individual", "design", PC, "overall design: frozen PBMC of a healthy individual infected ex vivo with S. Typhi; rep1-4 are replicates"),
 "GSE286321": ("MIX", "explicit", PC, "adipose-derived regenerative cells of male no. 01-07 and female no. 01-07; some donors give two samples"),
 "GSE287853": ("=PGP1", "design", CL, f"{L}: PGP1 iPSC-derived microglia-like cells with six transcription factors"),
 "GSE288487": ("=U-2 OS", "design", CL, f"{L}: U-2 OS, untreated and irradiated"),
 "GSE288786": ("T", "label", PT, "tonsil samples: HPV-negative 1-2, HPV-positive 1-5 and control 1-3"),
 "GSE289975": ("T", "label", PT, "decidual immune cells of healthy pregnancies HP1-HP3 and advanced maternal age AMA1-AMA2"),
 "GSE290860": ("T", "label", PT, "fetal temporomandibular joint condyle at 12, 15, 19, 22 and 26 gestational weeks (distinct fetuses)"),
 "GSE291370": ("G", "unstated", CL, "iPSC-derived cardiac fibroblasts on soft and stiff substrates (three wells pooled per library); line not stated"),
 "GSE293457": ("=H7 A81.BRN3b.mCherry", "design", OR, f"{L}: H7 A81.BRN3b.mCherry retinal organoids, retinoic acid conditions"),
 "GSE295173": ("MIX", "label", "MIXT", "healthy controls HC1-HC2 and patients MM4014-MM5040 at day 3 and 7; GM-CSF/M-CSF cultures and thawed cells"),
 "GSE296693": ("t:Lot (\\w+)", "label", PC, "HUVEC lots PT25, PT19, LA42 and LA82; the overall design states each lot pools at least three donors"),
 "GSE297720": ("G", "unstated", OT, "PBMC-derived sorted populations and seven defined RNA mixtures; the titles and library descriptions disagree on which population each sorted sample is, and donors are not stated"),
 "GSE298420": ("=HuCC-A1", "design", XG, f"{L}: HuCC-A1 cholangiocarcinoma xenografts treated with anti-claudin-1 or isotype"),
 "GSE298806": ("f:^cell line$", "design", OR, f"{L}s: iPSC DF6-9-9T.B and iPSC(IMR90) clone 4 neurosphere models"),
 "GSE298857": ("=TF-1", "design", CL, f"{L}: TF-1 expressing TPOR with CSF2RB variants"),
 "GSE300436": ("=H9", "design", OR, f"{L}: H9-derived cerebral organoids, vascularised and Zika-infected"),
 "GSE301348": ("=ATCC-1023", "design", OR, f"{L}: ATCC-1023 cerebral organoids, mock-inoculated"),
 "GSE301351": ("t:(HG\\d+)", "explicit", PT, "GIST patient code HG589-HG722; sorted gamma-delta T cells from tumour and blood of one patient"),
 "GSE303787": ("MIX", "unstated", "MIXT", "iPSC-derived spinal progenitor differentiation and a graft recovered from mouse spinal cord; line not stated"),
 "GSE303977": ("=WIBR1", "design", OR, f"{L}: WIBR1 hESC cerebral organoids; each split-seq library holds the MECP2 wild-type and mutant lines of the same background"),
 "GSE305139": ("d:Library name: (\\w+)", "explicit", PT, "fetal brain libraries B11C2-B14C1 with the name field giving the fetus number, sex and post-conceptional week; B12D2 is marked not in the final analysis"),
 "GSE305281": ("t:_(\\d+),", "design", PT, "hysteroscopic endometrium and endometrial polyp with the same number are one woman (summary: five polyps and four adjacent endometrium)"),
 "GSE305305": ("t:'(AML\\d+)'", "explicit", PT, "patient code in title; post-transplant marrow, so each library is a chimeric mixture of patient and graft donor cells (CD34/CD117-enriched and unenriched)"),
 "GSE305549": ("T", "label", PT, "glioma sample codes ID_S###, ID_### and S2507##"),
 "GSE306267": ("MIX", "design", "MIXT", f"{L}: OV4 ovarian tumour cells, in vitro and FACS-sorted from orthotopic NSG-mouse tumours"),
 "GSE307359": ("=H9", "design", CL, f"{L}: H9-derived dorsal and ventral spinal neurons, mono- and co-culture"),
 "GSE307815": ("=B3", "design", PC, "pancreatic islets of preparation B3; control and MYT1/MYT3 mutant samples are edited cells of the same donor"),
 "GSE309354": ("=A18945", "design", CL, f"{L}: A18945 iPSC-derived microglia, LRRK2 wild type and knockout, interferon-gamma"),
 "GSE309679": ("MIX", "label", PT, "pancreatic tumours P1219-P8264 (P2846, P2846_GR and P2846_wt are one patient); the normal pancreas and PancPEC samples name no donor"),
 "GSE310542": ("f:^donor$", "explicit", PT, "donor field (A01-C09); abdominal and upper-neck biopsy per donor"),
 "GSE315138": ("t:^(\\S+?)(?: GEX| CSPL|$)", "label", PT, "duodenal biopsies Healthy1/2, celiac1/2, a2_2024 and celiac403; GEX and CSPL libraries share cells"),
 "GSE319635": ("f:^cell line$", "design", CL, f"{L}s: HepG2 and immortalised aortic endothelial and hepatic stellate cells"),
 "GSE320009": ("=U266", "design", CL, f"{L}: U266 myeloma with riboflavin and bacteria"),
 "GSE324998": ("t:(donor\\d+)", "label", PT, "osteoarthritic femoral head donor1-donor14 in five batches"),
 "GSE325391": ("MIX", "label", PT, "dentate gyrus punches labelled sample and run, with sex, age and group; two different people are both 'Sample1 of Run5', so the group is part of the label"),
 "GSE327404": ("G", "unstated", PC, "human T cells after vaccination with BAPC or UniCVac constructs; donor not stated"),
 "GSE329346": ("G", "unstated", OR, "kidney organoids treated with DMSO or EHDPP; line not stated"),
 "GSE331527": ("=GM03348", "design", CL, f"{L}: GM03348 hiPSC-cardiomyocytes with engineered deletions"),
 "GSE334564": ("t:sample (\\d)", "design", OR, "ileal enteroids (n=3): the NEC and HA-treated libraries of a sample number are one enteroid line"),
 "GSE336563": ("t:^(Donor \\d)", "explicit", PC, "donor number in title; mammary cells with vehicle or octanoic acid"),
 "GSE337700": ("T", "label", PT, "fractured bone: controls G0531-G0607 and non-union NUBF01-NUBF05"),
 "GSE338025": ("f:^model source$", "explicit", OR, "model source field (PDX-derived organoids HCI-003, HCI-005, HCI-011); MN87-MN94 are experimental replicates"),
 "GSE338107": ("t:^([\\w-]+?)_", "label", PC, "trial participant codes 101-0006 to 115-0017 and HOOK26-HOOK62; PBMC infected ex vivo with arenaviral vectors or mock"),
 "GSE344687": ("t:, (VS\\d+),", "explicit", PT, "vestibular schwannoma code VS01-VS13; GEX and ATAC libraries of one tumour"),
 "GSE349089": ("t:Patient(\\d+)", "explicit", PT, "patient number in title; pre-treatment AML marrow"),
 "GSE350894": ("G", "unstated", PT, "skin biopsies at vehicle, scalp-fibroblast and sole-fibroblast injection sites; donor(s) not stated"),
 "GSE352939": ("=H1", "design", CL, f"{L}: H1 hESC Hippo time course; the eight sublibraries are technical splits of one pooled experiment"),
 "GSE94957": ("=HeLa", "design", CL, f"{L}: HeLa with SUV3 or PNPase knockdown, dsRNA IP and input"),
 "GSE95542": ("G", "unstated", PC, "prostate stem-like (VCH1-3) and progenitor (VCL1-3) cultures; whether a VCH and a VCL number share a donor is not stated"),
}
SX = {"male": "M", "female": "F", "m": "M", "f": "F", "males": "M", "females": "F"}
SEXKEY = r"^(sex|gender|patient sex|patient gender|donor sex|donor gender)$"
POOLGSE = {"GSE103111", "GSE117450", "GSE121380", "GSE123604", "GSE124885", "GSE136148", "GSE158291", "GSE182861",
           "GSE223808", "GSE225652", "GSE229379", "GSE255687", "GSE265753", "GSE273781", "GSE296693", "GSE305305",
           "GSE128639", "GSE158704"}


def mixed(r):                                              # series whose samples need more than one rule
    g, ti, ch, ds = r.gse, r.title, r.ch, r.desc
    if g == "GSE110727":
        d = field(ch, r"^individual$")
        return (d, "explicit", PT, False) if d else ("SH-SY5Y", "design", CL, False)
    if g == "GSE116222":
        lab, kind = re.match(r"([ABC])\d", ti).group(1), ("HC" if "healthy" in ti else "UC")
        return f"{lab}-{kind}", "design", PT, False
    if g == "GSE116621":
        return ("TS543", "design", CL, False) if "TS543" in ti else ("PJ030", "explicit", PT, False)
    if g == "GSE119428":
        st = field(ch, r"^sample type$")
        if "Xenograft" in st: return "breast cancer xenograft", "design", XG, False
        if "Jurkat" in st: return "Jurkat", "design", CL, False
        return r.gsm, "unstated", PT, False
    if g == "GSE120446":
        lab = ti.replace("Bone marrow ", "").strip()
        return re.match(r"([A-Z])", lab).group(1), "label", PT, False
    if g == "GSE121477":
        return ("HT1080" if "HT1080" in ch else "NHDF"), "design", CL, False
    if g == "GSE123604":
        n = field(ch, r"^sample name$")
        return ("cell line mixture" if n.startswith("Mixture") else n), "design", CL, n.startswith("Mixture")
    if g == "GSE130784":
        cl, ct = field(ch, r"^cell line$"), field(ch, r"^cell type$")
        if cl: return cl, "design", CL, ("and" in cl or "," in cl)
        return r.gsm, "unstated", (PT if "PBMC" in ct else OT), False
    if g == "GSE132672":
        d = field(ch, r"^donorid$")
        if d in ("H28126", "H1", "WTC10", "H2B"): return d, "design", OR, False
        return r.gsm, "unstated", OR, False
    if g == "GSE138979":
        st = CL if "iPSC" in field(ch, r"^cell type$") else (PT if "Fetal heart" in field(ch, r"^tissue$") else OT)
        return r.gsm, "unstated", (OT if "co-cultured" in ti else st), ("co-cultured" in ti)
    if g == "GSE141636":
        return "SH-SY5Y", "design", (XG if field(ch, r"^xenograft model$") == "mouse" else CL), False
    if g == "GSE141946":
        code = re.search(r"(UP-\d+)", ti).group(1)
        return code, "explicit", (OR if ("GBO" in ti or "wk" in ti) else PT), False
    if g == "GSE151117":
        es = "ES" in field(ch, r"^cell type$")
        return ("HUES8" if es else "iPSC line"), "design", (XG if "Transplanted" in ti else CL), False
    if g == "GSE155850":
        m = re.match(r"(Healthy|HS)[ _](\d)", ti)
        return f"{m.group(1)} {m.group(2)}", "design", PT, False
    if g == "GSE156405":
        m = re.search(r"(P\d)$|(Vaginal|Liver|Lung|Peritoneal) metastasis|PBMC-(\w+)$|cell-(\w+)$", ti)
        key = {"Vaginal": "VM", "Liver": "LiM", "Lung": "LuM", "Peritoneal": "PM"}
        v = next((x for x in m.groups() if x), "") if m else ""
        return (key.get(v, v) or r.gsm), ("label" if v else "unstated"), PT, False
    if g == "GSE158704":
        if "Slide" in ti: return r.gsm, "unstated", PT, False
        base = re.sub(r" - (Gene Expression|Hashing Antibody).*", "", ti).strip()
        return base, "label", PT, True
    if g == "GSE158926":
        if ti.startswith("sc "): return ti[3:].strip() + " [sc]", "label", PT, False
        return re.sub(r" (prior to|after) tr.*", "", ti).strip(), "label", PT, False
    if g == "GSE174431":
        m = re.match(r"Pt(\d)", ti)
        return (m.group(1) if m else ti), ("explicit" if m else "label"), PT, False
    if g == "GSE174609":
        m = re.match(r"(Ctrl|Pre|Post)(\d)", ti)
        return (f"Ctrl{m.group(2)}" if m.group(1) == "Ctrl" else f"periodontitis {m.group(2)}"), "design", PT, False
    if g == "GSE182694":
        cl = field(ch, r"^cell line$").replace("-Treated", "")
        return (re.sub(r"MCF7.*", "MCF7", cl)), "design", CL, False
    if g == "GSE182861":
        base = re.sub(r"_(GEX|VDJ|TCR)(_HTO)?$", "", ti)
        codes = re.findall(r"(?:MF|SZ|HC|HB)\d+|\d+", base)
        return base, "label", PT, bool(re.search(r"and|_\d_\d|SZ29_MF25", base))
    if g == "GSE186128":
        if re.search(r"SE5", ti): return "SEES5", "design", CL, False
        m = re.match(r"(SEES\d|ADSC|EDOM|BJ|2B)", ti)
        return (m.group(1) if m else r.gsm), ("design" if m else "unstated"), CL, False
    if g == "GSE188531":
        m = re.search(r"(ACa\d+)", ti)
        if m: return m.group(1), "label", PT, False
        return "skin donor", "design", (PT if ti == "skin_dna_exome" else PC), False
    if g == "GSE191204":
        ct = field(ch, r"^cell type$")
        who = "S2-VP10" if ct.startswith("S2-VP10") else ("PDO#1" if ct.startswith("PDO#1") else "PANC-1")
        st = XG if field(ch, r"^model$") == "xenograft" else (OR if who == "PDO#1" else CL)
        return who, "design", st, False
    if g == "GSE195709":
        if "PDX" in ti: return re.match(r"(\S+) PDX", ti).group(1), "label", XG, False
        if ti.startswith("RD"): return "RD", "design", CL, False
        return re.match(r"(\d+)", ti).group(1), "label", PT, False
    if g == "GSE197452":
        if field(ch, r"^sample type$") == "Cell Line": return "Perturb-seq cell line", "design", CL, False
        return r.gsm, "unstated", PT, ("mixture" in ti)
    if g == "GSE198234":
        m = re.search(r"(?i)PIZZ(\d+)", ti)
        return f"PiZZ{m.group(1)}", "design", CL, False
    if g == "GSE213849":
        return re.match(r"(.+), patient (\d+)", ti).expand(r"\1 \2"), "label", PT, False
    if g == "GSE214607":
        m = re.match(r"(decidua|villi)(\d)", ti)
        cond = "normal" if "normal" in ti else "RM"
        return f"{cond}{m.group(2)}", "design", PT, False
    if g == "GSE218170":
        code = re.search(r"(EH\d|BD\d|cSCC\d)$", ti).group(1)
        return ("BD2" if code == "BD3" else code), "explicit", PT, False
    if g == "GSE220468":
        return "one subject", "design", (PT if ti.startswith("CBMNC") else PC), False
    if g == "GSE222300":
        return ("PD patient" if "sigmoid" in ti else "CR patient"), "design", PT, False
    if g == "GSE224727":
        if "TS543" in ti: return "TS543", "design", CL, False
        return re.match(r"(TB\d+)", ti).group(1), "label", PT, False
    if g == "GSE229901":
        return "H1", "design", (XG if ti.startswith("mouse-") else CL), False
    if g == "GSE231638":
        return ("IMR90" if "Ctrl" in ti else "APPV717I patient iPSC"), "design", XG, False
    if g == "GSE234743":
        return re.match(r"(AML\d+)", ti).group(1), "explicit", (XG if "xeno" in ti else PT), False
    if g == "GSE235866":
        m = re.search(r"(RP13-1|RP13-2|WT3)", ti)
        return m.group(1), "design", OR, False
    if g == "GSE241468":
        sx, st, sj = field(ch, SEXKEY), field(ch, r"^subject status$"), field(ch, r"^subject id$")
        return f"{sx}-{st}-{sj}", "label", PT, False
    if g == "GSE242346":
        if ti.startswith("giaSC"):
            return re.sub(r"^giaSC, ", "", re.sub(r", replicate.*", "", ti)), "label", PC, True
        m = re.search(r"(individual \d|person \d)", ti)
        return (m.group(1) if m else r.gsm), ("label" if m else "unstated"), PC, False
    if g == "GSE242526":
        m = re.search(r"donor (\d)", ti)
        if m: return f"donor {m.group(1)}", "label", (OR if "organoid" in ti else PT), ("Transplanted" in ti)
        return "NCRM NL5", "label", (CL if "hiPSC" in ti or "iPSC" in ti else OR), False
    if g == "GSE244572":
        m = re.search(r"lines? ([\d, and]+?)[,_]", ti)
        if m:
            codes = re.findall(r"\d+", m.group(1))
            return "+".join(codes), "label", CL, len(codes) > 1
        d = re.search(r"donor(\d)", ti)
        return (f"donor {d.group(1)}" if d else r.gsm), ("label" if d else "unstated"), PC, False
    if g == "GSE248693":
        if "pool" in ti: return re.match(r"(cirrhosis\d)", ti).group(1) + " CellPlex pool", "label", PT, True
        return re.search(r"(CNAG_\d+)", ti).group(1), "label", PT, False
    if g == "GSE249058":
        return "KYSE30", "design", (XG if "in vivo" in ti else CL), False
    if g == "GSE164403":
        return field(ch, r"^patient number$"), "explicit", (OR if "organoid" in field(ch, r"^tissue$") else PT), "&" in field(ch, r"^patient number$")
    if g == "GSE217956":
        return re.match(r"(BLCa\d+)", ti).group(1), "explicit", (OR if "organoid" in ti else PT), False
    if g == "GSE253036":
        return ("HdLEC", "unstated", PC, False) if "LEC" in field(ch, r"^cell type$") else ("MDA-MB-231", "design", CL, False)
    if g == "GSE255687":
        codes = sorted({c.replace("_", "") for c in re.findall(r"(?:BM|L)_?\d+", ti)})
        return "+".join(codes), "label", PT, len(codes) > 1
    if g == "GSE256405":
        return ("HeLa", "design", CL, False) if "HeLa" in ti else ("HCM-SANG-0270-C20", "design", OR, False)
    if g == "GSE275995":
        return re.sub(r"_(EV|WWTR1|YAP1)$", "", field(ch, r"^cell line$")), "design", CL, False
    if g == "GSE286321":
        m = re.search(r"(Male|Female) no\. (\d+)", ti)
        return f"{m.group(1)} {m.group(2)}", "explicit", PC, False
    if g == "GSE295173":
        code = re.match(r"(HC\d|MM\d+)", ti).group(1)
        return code, "label", (PC if "in vitro culture" in field(ch, r"^treatment$") else PT), False
    if g == "GSE303787":
        return r.gsm, "unstated", (XG if "Transplantation" in ti else CL), False
    if g == "GSE306267":
        return "OV4", "design", (XG if ti.startswith("exVivo") else CL), False
    if g == "GSE309679":
        m = re.match(r"(P\d{4})", ti)
        return (m.group(1) if m else r.gsm), ("label" if m else "unstated"), PT, False
    if g == "GSE325391":
        m = re.match(r"(Sample\d) of (Run\d)", ti)
        return f"{m.group(1)}-{m.group(2)}-{field(r.ch, r'^group$')}", "label", PT, False
    raise KeyError(g)


def claim(r):
    sp, basis, st, note = R[r.gse]
    pool = r.gse in POOLGSE
    if sp == "MIX":
        d, basis, st, p2 = mixed(r)
        pool = pool or p2
    else:
        d = spec(sp)(r)
        if d == r.gsm: basis = "unstated"
    if st == "MIXT": st = OT                                  # only reached if a MIXT series misses its mixed() branch
    return str(d), basis, st, pool, note


out = M.apply(lambda r: pd.Series(claim(r), index=["claim_donor", "claim_basis", "sample_type", "claim_pool", "claim_note"]), axis=1)
M = pd.concat([M, out], axis=1)
# donor-level pools stated in a field or title (several people in one library)
M.loc[M.gse == "GSE103111", "claim_pool"] = True
M.loc[(M.gse == "GSE104858") & M.ch.str.contains("mscs isolated from: patient", case=False), "claim_pool"] = \
    M.loc[(M.gse == "GSE104858") & M.ch.str.contains("mscs isolated from: patient", case=False)].apply(
        lambda r: field(r.ch, r"^patient id #$") not in field(r.ch, r"^mscs isolated from$"), axis=1)
M.loc[(M.gse == "GSE121380") & ~M.ch.str.contains("patient origin: FA\\d+(?:, FA\\d+)+", regex=True), "claim_pool"] = False
M.loc[(M.gse == "GSE126321") & M.title.str.contains("MIXTURE"), "claim_pool"] = True
M.loc[(M.gse == "GSE109535") & M.title.str.contains("mix"), "claim_pool"] = True
M.loc[(M.gse == "GSE117450"), "claim_pool"] = M.loc[M.gse == "GSE117450", "title"].str.contains("Cellmix|CellPOP")
M.loc[(M.gse == "GSE141665") & (M.title == "HD4_HD5"), "claim_pool"] = True
M.loc[(M.gse == "GSE164403") & M.ch.str.contains("patient number: \\d+ & \\d+", regex=True), "claim_pool"] = True
M.loc[(M.gse == "GSE186433") & M.ch.str.contains("sample number: 07\\+08", regex=True), "claim_pool"] = True
M.loc[(M.gse == "GSE188639") & M.ch.str.contains("K562, HEK293"), "claim_pool"] = True
M.loc[(M.gse == "GSE197036") & M.ch.str.contains("donor id: P1, P5"), "claim_pool"] = True
M.loc[(M.gse == "GSE197452") & M.title.str.contains("mixture"), "claim_pool"] = True
M.loc[(M.gse == "GSE229379") & ~M.ch.str.contains("patient id: AGC-\\d+; AGC-\\d+", regex=True), "claim_pool"] = False
M.loc[(M.gse == "GSE248693") & ~M.title.str.contains("pool"), "claim_pool"] = False
M.loc[(M.gse == "GSE265753") & ~M.ch.str.contains("samples \\(multiplexed\\): \\S+, \\S+", regex=True), "claim_pool"] = False
M.loc[(M.gse == "GSE273781") & ~M.ch.str.contains("genotype: PAM\\d+,PAM", regex=True), "claim_pool"] = False
M.loc[(M.gse == "GSE124885"), "claim_pool"] = True
M.loc[(M.gse == "GSE136148"), "claim_pool"] = True
M.loc[(M.gse == "GSE223808"), "claim_pool"] = True
M.loc[(M.gse == "GSE305305"), "claim_pool"] = True
M.loc[(M.gse == "GSE225652"), "claim_pool"] = True
M.loc[(M.gse == "GSE128639"), "claim_pool"] = True
M.loc[(M.gse == "GSE158291"), "claim_pool"] = True
M.loc[(M.gse == "GSE296693"), "claim_pool"] = True

un = M.claim_basis == "unstated"
M.loc[un, "claim_donor"] = M.loc[un, "gsm"]
M.loc[un, "claim_note"] = "donor not stated, claim_donor = GSM; " + M.loc[un, "claim_note"]
M["claim_donor"] = M.gse + ":" + M.claim_donor

# sex: only where a record states it
M["claim_sex"] = M.ch.map(lambda s: field(s, SEXKEY).strip().lower().split(" ")[0]).map(SX).fillna("")
pick = lambda g, c: M.loc[M.gse == g, c]
M.loc[M.gse == "GSE110727", "claim_sex"] = pick("GSE110727", "ch").map(lambda s: field(s, r"^sex$").lower()).map(SX).fillna("")
M.loc[M.gse == "GSE186433", "claim_sex"] = pick("GSE186433", "ch").map(
    lambda s: SX.get(field(s, r"^gender$").lower(), "")).fillna("")          # 'pooled male and female' -> no claim
M.loc[M.gse == "GSE186128", "claim_sex"] = pick("GSE186128", "ch").map(lambda s: SX.get(field(s, r"^gender$").lower(), ""))
M.loc[M.gse == "GSE305139", "claim_sex"] = pick("GSE305139", "ch").map(lambda s: SX.get(field(s, r"^sex$").lower(), ""))
# GSE225652: donor heart and recipient in one library; a sex claim only when both are the same
rs = pick("GSE225652", "ch").map(lambda s: field(s, r"^recipient sex$").lower())
dsx = pick("GSE225652", "ch").map(lambda s: field(s, r"^donor sex$").lower())
M.loc[M.gse == "GSE225652", "claim_sex"] = [SX.get(a, "") if a == b else "" for a, b in zip(rs, dsx)]
M.loc[M.gse == "GSE244572", "claim_sex"] = pick("GSE244572", "ch").map(
    lambda s: SX.get(field(s, r"^donor gender$").lower(), ""))
M.loc[M.claim_pool, "claim_sex"] = ""                                        # a pooled library makes no single-person claim

cols = ["gse", "gsm", "title", "claim_donor", "claim_basis", "claim_sex", "claim_pool", "claim_note", "sample_type"]
M[cols].sort_values(["gse", "gsm"]).to_csv("raw/audit/geo/claims.tsv", sep="\t", index=False)

print(M.claim_basis.value_counts().to_string())
print(M.sample_type.value_counts().to_string())
print("pools:", int(M.claim_pool.sum()), "in", M.loc[M.claim_pool, "gse"].nunique(), "series")
print("sex stated:", int((M.claim_sex != "").sum()))
S = M.groupby("gse").agg(samples=("gsm", "size"), donors=("claim_donor", "nunique"))
print("GSMs", len(M), "series", M.gse.nunique(), "stated donors", M.claim_donor.nunique(),
      "series with >=2 distinct stated donors", int((S.donors >= 2).sum()))
