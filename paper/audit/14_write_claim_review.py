import pandas as pd
B = "/Volumes/ResearchData/Claude/cartprobe/raw/audit/geo/"
P = pd.read_csv(B + "flagged_pairs_for_review.tsv", sep="\t")
C, E, A = "correct", "extraction error", "record ambiguous"
S = {  # gse: (claim_check, corrected_reading, explanation, source)
 "GSE107073": (C, "", "All 19 GSMs give source OCI-AML2 (the 'cell line: MEF2C' field of GSM2475985-96 names the construct, not a line; no effect on flagged pairs). No donor-level reason stated; GSM2860578 is an ATAC-seq library: 'ATAC-sequencing of human leukemia cell line'.", "GSM2860578 characteristics 'cell line: OCI-AML2'; source_name of all GSMs; GSE107072 overall_design"),
 "GSE116141": (C, "", "Both GSMs carry 'subject id: 34' (oral mucosa vs blood sort, ~250-cell low-input bulk); no pooling or other reason stated.", "GSM characteristics 'subject id', 'number of cells'"),
 "GSE118127": (C, "", "All three GSMs carry 'patient id: P3'; overall design: '31 tissue samples from 5 ovaries'. No reason stated.", "GSM characteristics 'patient id'; Series overall_design"),
 "GSE121477": (E, "CoFib1-3 are NHDF, not HT1080 ('cell type: NHDF (Coculture with HT1080)'). So CoTum/HomTum vs CoFib (18 pairs) are stated different lines, and CoFib vs HomFib2/3 (5 pairs) are the same stated cell type. HomFib1 vs HomFib3 (1 pair) is record ambiguous: NHDF is a commercial primary-cell type named with no lot or donor code, which our own rule treats as unstated.", "Co-culture samples were picked by mouth pipette from a mixed culture and told apart by dye: 'A small number of HT1080 cells and fibroblast cells (20-50 cells) were manually retrieved'. Cross-contamination is possible.", "GSM characteristics 'cell type'; extract_protocol_ch1"),
 "GSE130888": (C, "", "Six short-term PD GSMs match 'short-term PD patients (PD less than 2 weeks, n = 6)', so 'rep' means patient. No reason stated.", "Series summary/overall_design"),
 "GSE132672": (C, "", "All YH10 GSMs carry 'donorid: WTC10' (S = Least Direct, P = Directed protocol); the paper lists WTC10 as one iPSC line. No reason stated. Side note, not flagged: the 1323_4 GSMs have 'donorid: H2B', but the paper calls this line 1323_4/13234.", "GSM characteristics 'donorid', 'protocol'; PMID 31996853 Methods"),
 "GSE135202": (E, "A Carnegie stage is not an embryo ID; GEO gives no embryo identifier. The paper dates the two CS13 dorsal-aorta collections differently ('CS 13 (30 dpc)' for 10x vs 'CS 13 (29 dpc)' for STRT-seq), so they are different embryos and not stated to be the same.", "Separate collections: droplet (10x) and well-based STRT-seq libraries from embryos of different ages.", "GSM characteristics 'development stage'; PMID 31501518 Results"),
 "GSE151878": (E, "GSM4592625 is a co-culture of hESC-cardiomyocytes and macrophages from an unstated source, so it should be treated as a mixed library (claim_pool), not as the hESC line alone. The hESC line itself is never named.", "Treatment protocol: 'macrophages were added into hPSC-derived cardiomyocytes and co-cultured'.", "GSM4592625 title; treatment_protocol_ch1"),
 "GSE163018": (C, "", "Line names (H28126, H1) are in the title and description of every GSM; overall design names 3 lines. Flagged pairs are ATAC vs RNA libraries of one line; no reason stated.", "GSM title/description; Series overall_design"),
 "GSE173252": (A, "Our label rule (distinct labels = distinct people) is not supported. Dermis, fascia and DD tissue were all taken at DD surgery, and GEO gives no patient IDs, so a dermis and a DD sample may come from the same patient. The record states neither 'same' nor 'different'.", "Overall design: 'All tissue was taken at the time of corrective surgery for DD.'", "Series overall_design; PMID 34274346 (abstract only, no sample-patient map)"),
 "GSE174609": (C, "", "Overall design: 'paired pre- and post treatment samples from 4 periodontitis patients'; descriptions Pre-3 / Post-3. No reason stated.", "Series overall_design; GSM description"),
 "GSE182694": (C, "", "Cell line fields MCF7s1r1, MCF7s1r2 and MCF7s2 all name MCF7. The s1/s2 suffixes are not explained, and the design says '17 scRNAseq samples without replicate', so separate MCF7 stocks are possible but not stated.", "GSM characteristics 'cell line'; Series overall_design"),
 "GSE191041": (C, "", "Nasal tissue 1 is 'disease: healthy donor' and nasal tissue 4 is 'disease: cystic fibrosis', so the record states two different people. No reason stated.", "GSM characteristics 'disease'"),
 "GSE214607": (E, "The -1/-2 suffixes are different patients, not replicates. The design states 16 samples from '5 normal samples and 3 RM samples' and pairs by full code ('NC_D6-1 and NC_V6-1'). The normal patients are 6-1, 7-1, 7-2, 8-1 and 8-2, each with decidua plus villi. All 7 flagged pairs are therefore stated different.", "Additional, not stated in record: villi are fetal (placental) and decidua maternal, so even same-code D/V pairs are mother vs conceptus.", "Series summary/overall_design; GSM description (NC_D7-1 etc.)"),
 "GSE220468": (E, "The same-individual statement covers only CBMNCs and HUVECs: 'CBMNCs and HUVECs from a same individual human subject'. The CB-ECFC library is cultured cells whose donor is not stated, so its two flagged pairs are unstated, not 'same'.", "Paper: CBMCs and 'HUVECs isolated from matching umbilical cords'; ECFC origin not given.", "Series overall_design; GSM6805279; PMID 36692963 Results"),
 "GSE235866": (E, "RP13-1A, 1B and 1C are three related patients, not clones of one line: 'three related RP type 13 patients (1A, 1B, 1C)'. Each Cas9- sample is the gene-corrected isogenic control of its own patient. Pair-level: Cas9-1A/1A and Cas9-1C/1C are correctly 'same'; the other 6 pairs are stated different (first-degree relatives).", "Relatedness of 1A/1B/1C (one family) is stated in the paper.", "PMID 38605034 Results; GSM description (1A3, 1B1, 1C1)"),
 "GSE237070": (C, "", "GSM7594326 is 'subject: patient 8', description OS8_Lymph_node_tissue_SP (a spatial library). No reason in the record why it would differ from the patient 8 scRNA samples.", "GSM characteristics 'subject'; description"),
 "GSE242526": (C, "", "Records are consistent per donor: donor 1 is right-hip marrow, 14 y, female; donor 2 is femur, 18 y, male. Design: 'Passage 2 hBMSC/SSCs from three donors'. No pooling stated.", "GSM source/age/sex; GSE242524 overall_design"),
 "GSE242790": (C, "", "All are 'individual: patient 1'. Every flagged pair involves a scTCR-seq library (GSM7770570/71, V(D)J-enriched): a library type, not a donor reason.", "GSM characteristics 'individual'; title"),
 "GSE249058": (C, "", "All are 'cell line: KYSE30' (KYSE30-Luc-GFP). The flagged pairs compare bulk RNA-seq of FACS-sorted CD44hi/lo cells with in-vitro scRNA; no reason stated.", "GSM characteristics; GSE249056/GSE249057 overall_design"),
 "GSE267108": (C, "", "Same patient name and description HRZ1; design: '8 tumor tissue samples from 8 lung adenocarcinoma patients'. The 'library type: oligo' GSM is the barcode-oligo companion library, not a transcriptome: a library type, not a donor reason.", "GSM title/description/'library type'; Series overall_design"),
 "GSE269521": (C, "", "Overall design: 'Isogenic human Panc-1 cells were randomly split into control and acid adaptation groups'. No reason stated.", "Series overall_design"),
 "GSE275070": (C, "", "Titles name distinct subjects ('Healthy Subject 4' vs 'Healthy Subject 5'). No pooling or shared-donor statement.", "GSM title"),
 "GSE301351": (C, "", "Library names HG610-T-gdT and HG610-P-gdT: tumour and blood of patient HG610. No reason stated.", "GSM title/description"),
 "GSE310542": (C, "", "Donor fields agree with the library names (6892.A07ab/A07up/B07ab/B07up). Summary: 'we recruited eight families'. A07 and B07 look like two members of family 07 (relatives; implied by the coding, not stated), processed in one batch 6892. Side note, not flagged: in batches 6158/6198 titles and library names disagree on tissue (GSM9303304 'Upper neck' is library 6158.B06ab; GSM9303305 'Abdominal' is 6198.A06up).", "GSM characteristics 'donor', 'batch'; description 'Library name'; Series summary"),
 "GSE331527": (C, "", "All are 'cell line: GM03348', with isogenic CRISPR clones: 'Isogenic lines were obtained via limited dilution cloning'. No reason stated.", "GSM characteristics; Series overall_design"),
 "GSE338025": (C, "", "'model source' is HCI-003/005/011, 'PDxOs ... generated from 3 patients'. All 96 flagged pairs involve RREMS libraries (enzymatic methyl conversion of DNA): a library type, not a donor reason.", "GSM characteristics 'model source', 'library type'; Series summary"),
}
def pair_check(r):
    g, a, b = r.gse, r.title_a, r.title_b
    if g == "GSE121477":
        return A if {a, b} == {"HomFib1", "HomFib3"} else E
    if g == "GSE235866":
        pa = a.replace("Cas9- ", "").split()[0]; pb = b.replace("Cas9- ", "").split()[0]
        return C if pa == pb else E
    return S[g][0]
P["claim_check"] = P.apply(pair_check, axis=1)
P[["gse", "gsm_a", "gsm_b", "claim_check"]].to_csv(B + "flagged_claim_review_pairs.tsv", sep="\t", index=False)
rows = []
for g, x in P.groupby("gse"):
    cc, cr, ex, src = S[g]
    if x.claim_check.nunique() > 1:
        cr = cr + " [pairs: " + ", ".join(f"{k} {v}" for k, v in x.claim_check.value_counts().items()) + "]"
    rows.append(dict(gse=g, pairs_flagged=len(x), claim_check=cc, corrected_reading=cr, explanation=ex, source=src))
assert len(rows) == 27 and set(S) == set(P.gse)
pd.DataFrame(rows).to_csv(B + "flagged_claim_review.tsv", sep="\t", index=False)
print(P.claim_check.value_counts().to_string()); print(pd.DataFrame(rows).claim_check.value_counts().to_string())
print(P[P.gse.isin(["GSE121477","GSE235866"])].groupby(["gse","claim_check"]).size())
