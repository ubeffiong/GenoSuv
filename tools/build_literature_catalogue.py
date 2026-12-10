"""Build draft catalogue rows from open-access papers, each row backed by a sentence read in the paper.

    python tools/build_literature_catalogue.py hbv

Text comes from NCBI's efetch (db=pmc), so it can be re-fetched and diffed (a copy is cached in .cache/). Citation and licence are read
from each article's own metadata. A row is written only when (a) its quote is found VERBATIM in the paper's text and (b) the quote
contains the substitution (reference residue + position, then the new residue, with slash lists such as 'T184A/C/F' read as separate
substitutions). Anything else stops the build with the row named. Every row is `draft`.
"""
from __future__ import annotations

import re
import sys
import urllib.request
import xml.etree.ElementTree as ET
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&rettype=xml&id="
NUM = "HBV reverse-transcriptase (rt) numbering as used in the paper"
LICENCES = {"by/2.0": "CC BY 2.0", "by/4.0": "CC BY 4.0", "by/3.0": "CC BY 3.0", "by-nc/4.0": "CC BY-NC 4.0 (non-commercial)",
            "by-nc/3.0": "CC BY-NC 3.0 (non-commercial)", "by-nc-nd/4.0": "CC BY-NC-ND 4.0 (non-commercial)"}
TIER_ORDER = ["clinical", "in_vitro_phenotype", "in_vitro_selection", "catalogue_listed", "structural_inference", "predicted"]
E, C, V, CL, SI, SEL = "entecavir", "clinical", "in_vitro_phenotype", "catalogue_listed", "structural_inference", "in_vitro_selection"
ENT = "observed in entecavir-treated patients as an entecavir-resistance substitution"

# pathogen -> [(pmcid, quote, target, numbering, [(reference residue, position, new residues, drug, effect, evidence tier)])]
SPECS = {
    "hbv": [
        ("PMC2820545",
         "Several different ETVr substitutions have been observed in ETV-treated patients, including T184A/C/F/G/I/L/M/S, S202C/G/I, and M250 I/L/V.",
         "RT", NUM, [("T", 184, "ACFGILMS", E, ENT, C), ("S", 202, "CGI", E, ENT, C), ("M", 250, "ILV", E, ENT, C)]),
        ("PMC2820545",
         "In contrast, resistance to adefovir leading to virologic breakthrough can arise from either A181 V or T substitutions [28], or N236T [29].",
         "RT", NUM, [("A", 181, "VT", "adefovir", "named in the paper as arising with adefovir virologic breakthrough", "catalogue_listed"),
                     ("N", 236, "T", "adefovir", "named in the paper as arising with adefovir virologic breakthrough", "catalogue_listed")]),
        ("PMC6257723",
         "The lamivudine mutations, rtM204I/V with or without rtL180M, along with other mutations are frequently detected in patients who exhibit entecavir resistance [59].",
         "RT", NUM, [("L", 180, "M", "lamivudine", "named in the review as a lamivudine mutation (with or without M204I/V), frequently detected in entecavir-resistant patients", "catalogue_listed")]),
        ("PMC6128232",
         "Phenotypic analysis of a recombinant clone harboring HBV substitutions rtL180M+rtA181C+rtM204V revealed a notable reduction in susceptibility to ETV (122‐fold greater than WT; Table 4).",
         "RT", NUM, [("A", 181, "C", E, "reduced susceptibility in a clone that also carried L180M and M204V (122-fold over wild type in the paper's assay); only with those substitutions", V)]),
        ("PMC6128232",
         "Cross‐resistance by HBV rtA181C was observed to LVD and LdT but not to ADV or TDF.",
         "RT", NUM, [("A", 181, "C", "lamivudine", "cross-resistance reported in the paper", V), ("A", 181, "C", "telbivudine", "cross-resistance reported in the paper", V)]),
        ("PMC6257723",
         "The rtM204I and rtM204V mutations, resulting in YIDD and YVDD, respectively, have been identified as primary resistance elements to lamivudine treatment [46].",
         "RT", NUM, [("M", 204, "IV", "lamivudine", "identified in the review as a primary resistance element to lamivudine treatment", C)]),
        ("PMC6257723",
         "Genotypic analysis has revealed that adefovir resistance is conferred by the substitution of threonine for asparagine at codon 236 (rtN236T) in the D domain, and alanine for threonone or valine at codon 181 (rtA181T/V) in the B domain of HBV polymerase RT [54].",
         "RT", NUM, [("N", 236, "T", "adefovir", "genotypic analysis in the review: adefovir resistance conferred by this substitution", C),
                     ("A", 181, "TV", "adefovir", "genotypic analysis in the review: adefovir resistance conferred by this substitution", C)]),
        ("PMC6257723",
         "The rtM204I substitution confers the primary resistance to telbivudine treatment and was frequently found with substitutions rtL80I/V and rtL180M.",
         "RT", NUM, [("M", 204, "I", "telbivudine", "the review: the primary resistance substitution to telbivudine", C),
                     ("L", 80, "IV", "telbivudine", "the review: frequently found together with M204I in telbivudine failure (a companion, not a standalone call)", "catalogue_listed"),
                     ("L", 180, "M", "telbivudine", "the review: frequently found together with M204I in telbivudine failure (a companion, not a standalone call)", "catalogue_listed")]),
        ("PMC6257723",
         "In vitro drug susceptibility assays showed that rtM204I, rtL180M + rtM204V, rtI169T/rtM250V and rtT184G/rtS202I mutations exerted strong resistance to telbivudine treatment [61].",
         "RT", NUM, [("I", 169, "T", "telbivudine", "in-vitro assays in the review: strong resistance in the combination named with M250V", V),
                     ("M", 250, "V", "telbivudine", "in-vitro assays in the review: strong resistance in the combination named with I169T", V),
                     ("T", 184, "G", "telbivudine", "in-vitro assays in the review: strong resistance in the combination named with S202I", V),
                     ("S", 202, "I", "telbivudine", "in-vitro assays in the review: strong resistance in the combination named with T184G", V),
                     ("M", 204, "V", "telbivudine", "in-vitro assays in the review: strong resistance in the combination named with L180M", V)]),
        ("PMC6257723",
         "In vitro drug susceptibility assays showed that the rtN236T mutation does not affect sensitivity to lamivudine, telbivudine and entecavir; however, rtA181T mutation decreased susceptibility to lamivudine (<10-fold), adefovir (2- to 8-fold) and tenofovir (2- to 3-fold) [55,56].",
         "RT", NUM, [("A", 181, "T", "lamivudine", "in-vitro assays in the review: decreased susceptibility (under 10-fold)", V),
                     ("A", 181, "T", "tenofovir", "in-vitro assays in the review: decreased susceptibility (2- to 3-fold)", V)]),
        ("PMC6257723",
         "A recent in vitro drug susceptibility assay demonstrated that the rtA194T mutation is associated with partial tenofovir resistance (5- to7-fold increase), regardless of rtL180M + rtM204V mutation, and negatively impacts the replication competence of HBV constructs.",
         "RT", NUM, [("A", 194, "T", "tenofovir", "in-vitro assay in the review: partial resistance (5- to 7-fold increase)", V)]),
        ("PMC6257723",
         "In vitro phenotypic analysis showed that mutation rtM204I was predominantly associated with clevudine resistance, whereas rtL229V was a compensatory mutation for the impaired replication of the rtM204I mutant.",
         "RT", NUM, [("M", 204, "I", "clevudine", "in-vitro phenotypic analysis in the review: predominantly associated with clevudine resistance", V)]),
        ("PMC5342551",
         "It has been reported that rtA181T+ rtN236T, rtA194T, rtP177G and rtF249A may increase viral replication and reduce the susceptibility to tenofovir [7–9].",
         "RT", NUM, [("P", 177, "G", "tenofovir", "reported in the paper as possibly reducing tenofovir susceptibility (with A194T, F249A and A181T+N236T)", "catalogue_listed"),
                     ("F", 249, "A", "tenofovir", "reported in the paper as possibly reducing tenofovir susceptibility (with P177G, A194T and A181T+N236T)", "catalogue_listed"),
                     ("N", 236, "T", "tenofovir", "reported in the paper as possibly reducing tenofovir susceptibility, together with A181T", "catalogue_listed")]),
        ("PMC5580456",
         "Resistance to LAM or LdT is conferred by rtM204I/V, which is often accompanied by rtL80I/V, rtL180M and/or rtV173L.",
         "RT", NUM, [("M", 204, "IV", "lamivudine", "stated in the paper: lamivudine resistance is conferred by this substitution", CL),
                     ("M", 204, "V", "telbivudine", "stated in the paper: telbivudine resistance is conferred by this substitution", CL),
                     ("L", 80, "IV", "lamivudine", "stated in the paper: often accompanies M204I/V (a companion, not a standalone call)", CL),
                     ("V", 173, "L", "lamivudine", "stated in the paper: often accompanies M204I/V (a companion, not a standalone call)", CL),
                     ("V", 173, "L", "telbivudine", "stated in the paper: often accompanies M204I/V (a companion, not a standalone call)", CL)]),
        ("PMC5580456",
         "Substitution of rtA181T/V can also cause decreased susceptibility to LAM or LdT.",
         "RT", NUM, [("A", 181, "TV", "lamivudine", "stated in the paper: can decrease susceptibility", CL), ("A", 181, "TV", "telbivudine", "stated in the paper: can decrease susceptibility", CL)]),
        ("PMC5580456",
         "Resistance to ETV needs a combination of substitutions of rtM204I/V and rtL180M plus one of the following substitutions: rtI169T, rtT184A/C/F/G/I/L/M/S, rtS202C/G/I or rtM250I/L/V.",
         "RT", NUM, [("I", 169, "T", E, "stated in the paper: one of the substitutions that, on top of M204I/V and L180M, gives entecavir resistance", CL),
                     ("M", 204, "IV", E, "stated in the paper: part of the background (with L180M) that entecavir resistance needs; not a standalone call", CL),
                     ("L", 180, "M", E, "stated in the paper: part of the background (with M204I/V) that entecavir resistance needs; not a standalone call", CL)]),
        ("PMC5580456",
         "Shirvani-Dastgerdi et al. [18] identified rtS78T as being partially responsible for multidrug resistance to ETV and TDF in two patients receiving ETV-TDF combination therapy.",
         "RT", NUM, [("S", 78, "T", E, "reported in two patients on entecavir plus tenofovir: partially responsible for multidrug resistance", C),
                     ("S", 78, "T", "tenofovir", "reported in two patients on entecavir plus tenofovir: partially responsible for multidrug resistance", C)]),
        ("PMC5580456",
         "The rtA186T substitution was responsible for ETV resistance and significantly reduced viral replication efficacy, while rtI163V substitution could sustain viral fitness and rescue the variant.",
         "RT", NUM, [("A", 186, "T", E, "reported in an entecavir-refractory patient: responsible for entecavir resistance, with reduced replication", CL)]),
        ("PMC7605321",
         "From these measurements we concluded that rtL229V mutants inhibited the antiviral susceptibility of LMV at a consistent level with the other classical LMV-resistance mutation, and further conferred resistance to ETV when accompanied by the additional rtM204V mutation simultaneously.",
         "RT", NUM, [("L", 229, "V", "lamivudine", "phenotype assay in the paper: reduced lamivudine susceptibility comparable to other classical lamivudine-resistance mutations", V),
                     ("L", 229, "V", E, "phenotype assay in the paper: resistance to entecavir only together with M204V (25.7-fold with M204V in the same paper)", V)]),
        ("PMC9312910",
         "Among these mutations, the rtA181T, rtI233V and rtN236T are known as the major ADV-resistant mutations.",
         "RT", NUM, [("I", 233, "V", "adefovir", "named in the paper as a major adefovir-resistant mutation", CL)]),
        ("PMC7914950",
         "Despite its high genetic barrier to resistance, we have previously reported that a novel quadruple mutation (CYEI; rtS106C (C), rtH126Y (Y), rtD134E (E), and rtL269I (I)) is associated with tenofovir resistance [11].",
         "RT", NUM, [("S", 106, "C", "tenofovir", "part of a reported quadruple combination (with H126Y, D134E, L269I) associated with tenofovir resistance; not a standalone call", CL),
                     ("H", 126, "Y", "tenofovir", "part of a reported quadruple combination (with S106C, D134E, L269I) associated with tenofovir resistance; not a standalone call", CL),
                     ("D", 134, "E", "tenofovir", "part of a reported quadruple combination (with S106C, H126Y, L269I) associated with tenofovir resistance; not a standalone call", CL),
                     ("L", 269, "I", "tenofovir", "part of a reported quadruple combination (with S106C, H126Y, D134E) associated with tenofovir resistance; not a standalone call", CL)]),
        ("PMC7914950",
         "In particular, Clones 1-29 and 4-7 showed slightly increased resistance to tenofovir (Figure 3d), suggesting that the rtT301A substitution may diminish replication capability and increase tenofovir resistance simultaneously.",
         "RT", NUM, [("T", 301, "A", "tenofovir", "phenotype assay in the paper: slightly increased tenofovir resistance, in clones that already carried tenofovir-resistance substitutions", V)]),
        ("PMC4152281",
         "A181T provides an example of adefovir resistance, showing a reduction of affinity by more than 5 Kcal/mol.",
         "RT", NUM, [("A", 181, "T", "adefovir", "modelled binding affinity falls by more than 5 kcal/mol (a calculation, not an assay)", SI)]),
        ("PMC4152281",
         "The S78T substitution shows a large affinity loss for tenofovir (−11.54 to −7.48), a moderate reduction for dATP (−7.40 to −5.95) and dGTP (−9.41 to −7.01) and a relatively minor decrease for adefovir (−9.10 to −8.16).",
         "RT", NUM, [("S", 78, "T", "tenofovir", "modelled: large loss of tenofovir binding affinity (a calculation, not an assay)", SI)]),
        ("PMC6455135",
         "In this study, we focused on the identification of a novel HBV mutation pattern from ETV-refractory patients, i.e. rtL180M+A181C+M204V.",
         "RT", NUM, [("A", 181, "C", E, "novel pattern L180M+A181C+M204V identified in entecavir-refractory patients; seen only together with those substitutions", C)]),
        ("PMC4379075",
         "There are certain well-known sites in HBV RT region as indicators for the resistance to lamivudine (rtV173L, rtL180M, rtM204V/I and rtA181V/T), adefovir (rtA181V/T and rtN236T) or entecavir (rtI169T, rtI184G, rtS202G/I, and rtM250V) etc",
         "RT", NUM, [("V", 173, "L", "lamivudine", "listed in the paper as a well-known indicator site for lamivudine resistance", CL),
                     ("A", 181, "VT", "lamivudine", "listed in the paper as a well-known indicator site for lamivudine resistance", CL),
                     ("S", 202, "GI", E, "listed in the paper as a well-known indicator site for entecavir resistance", CL),
                     ("M", 250, "V", E, "listed in the paper as a well-known indicator site for entecavir resistance", CL)]),
        ("PMC4379075",
         "For instance, rtV191I, rtV207I, rtL229V were associated with lamivudine resistance[26–28], and rtA181S, rtV214A, rtE218D were associated with adefovir resistance[29–31].",
         "RT", NUM, [("V", 191, "I", "lamivudine", "stated in the paper as associated with lamivudine resistance", CL),
                     ("V", 207, "I", "lamivudine", "stated in the paper as associated with lamivudine resistance", CL),
                     ("A", 181, "S", "adefovir", "stated in the paper as associated with adefovir resistance", CL),
                     ("V", 214, "A", "adefovir", "stated in the paper as associated with adefovir resistance", CL),
                     ("E", 218, "D", "adefovir", "stated in the paper as associated with adefovir resistance", CL)]),
        ("PMC4722087",
         "The key LAM resistant mutant is at the YMDD locus in the catalytic domain of the HBV polymerase gene (rtM204I/V/S), which may confer cross-resistance to other drugs in the l-nucleoside group, such as telbivudine and entecavir.",
         "RT", NUM, [("M", 204, "S", "lamivudine", "stated in the guideline: a key lamivudine-resistant mutant at the YMDD locus", CL),
                     ("M", 204, "ISV", "telbivudine", "stated in the guideline: may confer cross-resistance to telbivudine", CL),
                     ("M", 204, "ISV", E, "stated in the guideline: may confer cross-resistance to entecavir (entecavir resistance needs further substitutions)", CL)]),
        ("PMC4722087",
         "Another LAM resistant mutation, rtA181T/V, may confer cross-resistance to adefovir and telbivudine, and has partial resistance to tenofovir.",
         "RT", NUM, [("A", 181, "TV", "telbivudine", "stated in the guideline: may confer cross-resistance", CL),
                     ("A", 181, "TV", "tenofovir", "stated in the guideline: partial resistance", CL)]),
        ("PMC4722087",
         "The substitution rtN236T has partial cross-resistance to tenofovir, but it is sensitive to LAM, LdT and entecavir [179].",
         "RT", NUM, [("N", 236, "T", "tenofovir", "stated in the guideline: partial cross-resistance to tenofovir", CL)]),
        ("PMC4231392",
         "It has reported that rtA194T mutation was associated with tenofovir (TDF), and it could be selected by long-term application of ADV [18].",
         "RT", NUM, [("A", 194, "T", "tenofovir", "stated in the paper as associated with tenofovir", CL)]),
        ("PMC8868672",
         "Besides, as shown in Table 4, the IC50 value of the rtL180M mutant was more than 5 times than that of WT rendering partial-resistant to BFV.",
         "RT", NUM, [("L", 180, "M", "besifovir", "phenotype assay in the paper: IC50 more than 5 times wild type (partial resistance)", V)]),
        ("PMC8868672",
         "Based on RT-qPCR data, the rtM204V mutant IC50 value for BFV was more than 50 µM, meaning that it could induces resistance to BFV per se.",
         "RT", NUM, [("M", 204, "V", "besifovir", "phenotype assay in the paper: IC50 above 50 micromolar; in the same paper resistance appeared efficiently only with L180M and M204V together", V)]),
        ("PMC3933355",
         "Phenotypic analysis of drug resistance showed that rtM204Q and rtM204I mutants had 76-fold and 1396-fold increased LAM EC50 of the wild-type strain respectively, and both of the mutants remained susceptible to ADV, ETV and TDF compared to the wild-type strain.",
         "RT", NUM, [("M", 204, "Q", "lamivudine", "phenotype assay in the paper: 76-fold increased lamivudine EC50 (a newly reported substitution; susceptible to adefovir, entecavir and tenofovir)", V),
                     ("M", 204, "I", "lamivudine", "phenotype assay in the paper: 1396-fold increased lamivudine EC50", V)]),
        ("PMC3933355",
         "Signature LAM resistance mutations have been mapped to the tyrosine-methionine-aspartate-aspartate (YMDD) locus in the catalytic or C domain of HBV reverse transcriptase (RT) region [8], [9], and the primary resistance mutations are isoleucine (I), valine (V), or occasionally serine (S) that were designated rtM204I/V/S.",
         "RT", NUM, [("M", 204, "ISV", "lamivudine", "stated in the paper: primary lamivudine-resistance mutations at the YMDD locus", CL)]),
        ("PMC4556173",
         "An in vitro drug susceptibility assay demonstrated the association of similar mutations, namely rtA194T, rtL181T/V, and/or rtN236T, with TDF resistance [2].",
         "RT", NUM, [("A", 194, "T", "tenofovir", "in-vitro susceptibility assay cited in the paper: associated with tenofovir resistance", V),
                     ("N", 236, "T", "tenofovir", "in-vitro susceptibility assay cited in the paper: associated with tenofovir resistance", V)]),
        ("PMC8033640",
         "S78T was defined by sequencing HBV from two individuals in whom viraemia was not suppressed by TDF, combined with in vitro assays 23, while A194T was only defined in vitro 28.",
         "RT", NUM, [("S", 78, "T", "tenofovir", "systematic review of tenofovir: defined by sequencing two patients not suppressed on tenofovir, plus in-vitro assays", C),
                     ("A", 194, "T", "tenofovir", "systematic review of tenofovir: defined only in vitro", V)]),
        ("PMC8033640",
         "The most frequently described RAMs were L180M 22, 31, 32, A181T/V 27, 30, 31, 34, M204I/V 9, 22, 31, 32, and N236T 27, 30, 34, which were all identified through sequencing and tested in in vitro assays to measure the effect of TDF on viral replication in cell lines.",
         "RT", NUM, [("L", 180, "M", "tenofovir", "systematic review of tenofovir: among the most frequently described resistance-associated substitutions, tested in vitro (a lamivudine/entecavir background substitution, not a standalone call)", V),
                     ("A", 181, "TV", "tenofovir", "systematic review of tenofovir: among the most frequently described resistance-associated substitutions, tested in vitro", V),
                     ("M", 204, "IV", "tenofovir", "systematic review of tenofovir: among the most frequently described resistance-associated substitutions, tested in vitro (a lamivudine background substitution, not a standalone call)", V),
                     ("N", 236, "T", "tenofovir", "systematic review of tenofovir: among the most frequently described resistance-associated substitutions, tested in vitro", V)]),
        ("PMC6095632",
         "All these mutations are associated with 3TC resistance; rtA181V has also been associated with reduced susceptibility to TDF [7,15].",
         "RT", NUM, [("A", 181, "V", "tenofovir", "stated in the review: associated with reduced susceptibility to tenofovir", CL)]),
    ],
    "lassa": [
        ("PMC6322784",
         "The reciprocal substitution in the lineage IV background, Josiah V435I, exhibited reduced sensitivity to LHF-535, demonstrating that this position is responsible for modulating the divergent sensitivity of the LP strain",
         "GPC", "Lassa glycoprotein (GP) numbering of lineage IV (Josiah) as used in the paper; other lineages are offset by one", [("V", 435, "I", "LHF-535", "phenotype assay in the paper: the substitution in a lineage IV glycoprotein gave reduced sensitivity to LHF-535", V)]),
        ("PMC12282416",
         "Besides, the V434I mutation on GP2 attenuates the effect of LHF-535 on LASV inhibition, according to the divergent drug sensitivity of the LP strain carrying this mutant (Madu et al., 2018).",
         "GPC", "Lassa GP2 numbering as used in the paper (non-lineage-IV numbering)", [("V", 434, "I", "LHF-535", "stated in the paper, citing earlier work: attenuates the effect of LHF-535", CL)]),
        ("PMC8103687",
         "We introduced the F446L mutation into the GPC and generated a pseudotype of the mutant, LASVF446Lpv. LASVF446Lpv exhibited resistance to casticin.",
         "GPC", "Lassa GPC numbering as used in the paper", [("F", 446, "L", "casticin", "phenotype assay in the paper: a Lassa pseudotype carrying this substitution was resistant to casticin", V)]),
    ],
    "mpox": [
        ("PMC10683829",
         "We confirmed 11 amino acid mutations (H238Q, Y258C, N267D, N267del, D283G, A288P, A290V, D294V, A295E, L297ins, I372N) that were previously identified in other OPXV (19,20,25–28) as resistant by phenotypic testing (Table 2).",
         "F13", "F13 (VP37, F13L gene product) numbering as used in the paper", [(w, p, a, "tecovirimat", "the paper (a tecovirimat-resistance study) lists it as confirmed resistant by phenotypic testing, previously identified in other orthopoxviruses", V) for w, p, a in [("H", 238, "Q"), ("Y", 258, "C"), ("N", 267, "D"), ("D", 283, "G"), ("A", 288, "P"), ("A", 290, "V"), ("D", 294, "V"), ("A", 295, "E"), ("I", 372, "N")]]),
        ("PMC10683829",
         "One confirmed resistance mutation, T289A, had not been described before the 2022 mpox outbreak (26).",
         "F13", "F13 (VP37) numbering as used in the paper", [("T", 289, "A", "tecovirimat", "confirmed resistance mutation in the paper (up to 8-fold increase in EC50 against the clade IIa reference strain)", V)]),
        ("PMC10683816",
         "VP37 D283G has been associated with high-level phenotypic tecovirimat resistance in poxviruses (3,11).",
         "F13", "F13 (VP37) numbering as used in the paper", [("D", 283, "G", "tecovirimat", "stated in the case report: associated with high-level phenotypic resistance in poxviruses", CL)]),
        ("PMC10683816",
         "WGS of the week 8 lesion showed an A290V mutation in the VP37 protein, which has been associated with high-level phenotypic resistance to tecovirimat in orthopoxviruses (3,11).",
         "F13", "F13 (VP37) numbering as used in the paper", [("A", 290, "V", "tecovirimat", "seen in a patient lesion with suspected resistance; stated as associated with high-level resistance in orthopoxviruses", CL)]),
        ("PMC11879855",
         "Four escape mutations known to produce higher resistance to tecovirimat (Y258C, A288P, A290V and I372N) were located at the centre of the interface (Fig. 1b and Supplementary Table 3).",
         "F13", "F13 numbering as used in the paper", [("Y", 258, "C", "tecovirimat", "stated in the paper as a known escape mutation giving higher resistance", CL), ("A", 288, "P", "tecovirimat", "stated in the paper as a known escape mutation giving higher resistance", CL),
                                                         ("A", 290, "V", "tecovirimat", "stated in the paper as a known escape mutation giving higher resistance", CL), ("I", 372, "N", "tecovirimat", "stated in the paper as a known escape mutation giving higher resistance", CL)]),
        ("PMC11879855",
         "The control mutants completely (A295E, 4MUT) or partially (G277C) escaped tecovirimat, as determined by measurements of both plaque number and plaque area (Fig. 6c), providing evidence that F13 substitutions conferring tecovirimat resistance in MPXV are also transferable to VACV.",
         "F13", "F13 numbering as used in the paper; assayed in recombinant vaccinia virus", [("A", 295, "E", "tecovirimat", "phenotype assay in recombinant vaccinia: completely escaped tecovirimat", V), ("G", 277, "C", "tecovirimat", "phenotype assay in recombinant vaccinia: partially escaped tecovirimat (identified in vitro, not reported in mpox patients)", V)]),
        ("PMC11879855",
         "However, we identified three potential escape mutants in MPXV clade II sequences: L296F, D280Y and P243A, all from an immunocompromised patient treated with tecovirimat27.",
         "F13", "F13 numbering as used in the paper", [("L", 296, "F", "tecovirimat", "called a potential escape mutant in the paper (sequences from a treated patient); not phenotyped there", CL), ("D", 280, "Y", "tecovirimat", "called a potential escape mutant in the paper (sequences from a treated patient); not phenotyped there", CL), ("P", 243, "A", "tecovirimat", "called a potential escape mutant in the paper (sequences from a treated patient); not phenotyped there", CL)]),
        ("PMC12396559",
         "However, the EC50 value of TEC against MPXVRTEC/A290V (Clade IIb) was about 130-fold greater with 0.13 ± 0.01 µM than MPXVSPL2A7(Clade IIb).",
         "F13", "F13 numbering as used in the paper", [("A", 290, "V", "tecovirimat", "phenotype assay in the paper: an isolate carrying this substitution had about 130-fold greater EC50", V)]),
        ("PMC11452800",
         "The A290V and I372N changes have previously been associated with tecovirimat resistance [4–6].",
         "F13", "F13 numbering as used in the paper", [("A", 290, "V", "tecovirimat", "reported in a patient with recurrence; stated as previously associated with resistance", CL), ("I", 372, "N", "tecovirimat", "reported in a patient with recurrence; stated as previously associated with resistance", CL)]),
        ("PMC13119303",
         "The VP37 amino acid sequence revealed that tecovirimat resistance–associated mutations (A288P, A290V, I372N) were detected in multiple tissues but not universally across all samples (Table 1, Fig. 2C).",
         "F13", "F13 (VP37) numbering as used in the paper", [("A", 288, "P", "tecovirimat", "detected in several tissues at autopsy and called resistance-associated in the paper", C), ("A", 290, "V", "tecovirimat", "detected in several tissues at autopsy and called resistance-associated in the paper", C), ("I", 372, "N", "tecovirimat", "detected in several tissues at autopsy and called resistance-associated in the paper", C)]),
        ("PMC11769280",
         "VACV resistance to TPOXX has been linked to several mutations including G277C in the F13L gene [21], whereas T289A and A290V mutations in F13L have been confirmed to confer MPXV with resistance to TPOXX [11].",
         "F13", "F13 numbering as used in the paper", [("G", 277, "C", "tecovirimat", "stated in the paper: linked to vaccinia resistance to tecovirimat (TPOXX)", CL), ("T", 289, "A", "tecovirimat", "stated in the paper: confirmed to confer resistance in MPXV", CL), ("A", 290, "V", "tecovirimat", "stated in the paper: confirmed to confer resistance in MPXV", CL)]),
        ("PMC12751290",
         "However, the potential for resistance is a concern, as evidenced by a study showing that a single F13L (G277C) mutation in cowpox virus conferred over 800-fold resistance to tecovirimat [15].",
         "F13", "F13 numbering as used in the paper; measured in cowpox virus", [("G", 277, "C", "tecovirimat", "cited phenotype result in cowpox virus: over 800-fold resistance", V)]),
    ],
    "rsv": [
        ("PMC8475503",
         "The K394R single mutation in F protein causes 1,250-fold resistance to BMS-433771 (26).",
         "F", "RSV fusion (F) protein numbering as used in the paper", [("K", 394, "R", "BMS-433771", "cited phenotype result: 1,250-fold resistance for the single substitution", V)]),
        ("PMC8475503",
         "the K394R mutation in RSV F protein is primarily responsible for viral resistance to LF-6",
         "F", "RSV fusion (F) protein numbering as used in the paper", [("K", 394, "R", "LF-6", "phenotype assays in the paper: primarily responsible for resistance to LF-6 (also cross-resistance to other fusion inhibitors there)", V)]),
        ("PMC8475503",
         "The RSV variant harboring a K394R/S398L double mutation in the F protein confers more than 30,000-fold resistance to TMC-353121 compared to that of the wild-type virus, whereas a S398L or D486N single mutation in the viral F protein only results in 194-fold or 2,474-fold resistance to this inhibitor, respectively (18).",
         "F", "RSV fusion (F) protein numbering as used in the paper", [("S", 398, "L", "TMC-353121", "cited phenotype result: 194-fold resistance as a single substitution (over 30,000-fold with K394R)", V), ("D", 486, "N", "TMC-353121", "cited phenotype result: 2,474-fold resistance as a single substitution", V)]),
        ("PMC12863690",
         "Among these resistant variants, L141F, T400I, and T400A variants displayed high levels of resistance (>3,703.7-fold) while K399N and F488L variants showed 124.1-fold and 577.4-fold resistance, respectively.",
         "F", "RSV fusion (F) protein numbering as used in the paper", [("L", 141, "F", "ziresovir", "phenotype assay in the paper: high-level resistance (over 3,703.7-fold)", V), ("T", 400, "I", "ziresovir", "phenotype assay in the paper: high-level resistance (over 3,703.7-fold)", V), ("T", 400, "A", "ziresovir", "phenotype assay in the paper: high-level resistance (over 3,703.7-fold)", V),
                                                    ("K", 399, "N", "ziresovir", "phenotype assay in the paper: 124.1-fold resistance", V), ("F", 488, "L", "ziresovir", "phenotype assay in the paper: 577.4-fold resistance", V)]),
        ("PMC12863690",
         "These findings further corroborate that resistance mutations F140L, D486N, and F488L critically influence the interaction between the F protein and ziresovir.",
         "F", "RSV fusion (F) protein numbering as used in the paper", [("F", 140, "L", "ziresovir", "stated in the paper as a resistance mutation affecting binding (binding assays and modelling)", CL), ("D", 486, "N", "ziresovir", "stated in the paper as a resistance mutation affecting binding (binding assays and modelling)", CL)]),
        ("PMC10356750",
         "Only three substitutions (I64T, N208S, and K68E) from two nirsevimab recipients infected with RSV B (both in the Phase 2b trial) were associated with nirsevimab resistance, with increases of >200-fold in the half-maximal inhibitory concentration (IC50) (Fig. 4).",
         "F", "RSV fusion (F) protein numbering as used in the paper", [("I", 64, "T", "nirsevimab", "found in a trial recipient with RSV B; resistance-associated, over 200-fold IC50 (seen with K68E in the paper)", C), ("N", 208, "S", "nirsevimab", "found in a trial recipient with RSV B; resistance-associated, over 200-fold IC50", C), ("K", 68, "E", "nirsevimab", "found in a trial recipient with RSV B; resistance-associated, over 200-fold IC50 (seen with I64T)", C)]),
        ("PMC12282093",
         "Pseudoviruses expressing F from recent RSV B strains with the K68Q, N201S, or N201T mutations were strongly resistant to nirsevimab and also escaped suptavumab and hRSV90",
         "F", "RSV B fusion (F) protein numbering as used in the paper", [("K", 68, "Q", "nirsevimab", "phenotype assay in the paper (pseudovirus): strongly resistant", V), ("N", 201, "S", "nirsevimab", "phenotype assay in the paper (pseudovirus): strongly resistant", V), ("N", 201, "T", "nirsevimab", "phenotype assay in the paper (pseudovirus): strongly resistant", V)]),
        ("PMC12282093",
         "These known escape mutations (K68Q/N and N201S/T) are found in a few sequences scattered across the global RSV-B F phylogenetic tree (Fig. 7A).",
         "F", "RSV B fusion (F) protein numbering as used in the paper", [("K", 68, "N", "nirsevimab", "stated in the paper as a known nirsevimab escape mutation", CL)]),
        ("PMC7993833",
         "EDP-938 had an EC50 of ~1.2 μM against the M109K mutant, which corresponded to a 26.9-fold increase over its EC50 against the recombinant RSV wild-type.",
         "N", "RSV nucleoprotein (N) numbering as used in the paper", [("M", 109, "K", "EDP-938", "phenotype assay in the paper: 26.9-fold increase in EC50", V)]),
        ("PMC7993833",
         "The EC50 against the I129M mutant was 170 nM, which corresponded to a 3.7-fold increase over wild-type.",
         "N", "RSV nucleoprotein (N) numbering as used in the paper", [("I", 129, "M", "EDP-938", "phenotype assay in the paper: 3.7-fold increase in EC50", V)]),
        ("PMC11841640",
         "However, N:L139I resulted in an approximately 10-fold decrease in both the EC50 and EC90 of EDP-938 (Table 1 and Figure 2A).",
         "N", "RSV nucleoprotein (N) numbering as used in the paper", [("L", 139, "I", "EDP-938", "phenotype assay in the paper: about 10-fold change in EC50 and EC90; emerged in a volunteer during treatment", V)]),
    ],
    "hev": [
        ("PMC10128057",
         "In clinical cases, the K1383N occurred in all four patients with RBV treatment failure, but in vitro studies showed that this mutation significantly increased RBV sensitivity, which contradicts the clinical phenotype (20, 21).",
         "ORF1", "HEV ORF1 (RdRp region) numbering as used in the paper", [("K", 1383, "N", "ribavirin", "seen in all four patients with ribavirin treatment failure, but in-vitro assays showed higher ribavirin sensitivity: clinical and laboratory findings disagree", C)]),
        ("PMC10128057",
         "Of note, the Y1320H/K1383N/G1634R/triple mutant is associated with RBV resistance in a clinical case, and in vitro studies showed that Y1320H and G1634R enhance HEV replication, whereas K1383N decreases HEV replication but increases RBV susceptibility, thereby contradicting the clinical observation (21).",
         "ORF1", "HEV ORF1 (RdRp region) numbering as used in the paper", [("Y", 1320, "H", "ribavirin", "part of a triple mutant seen in a ribavirin-resistant clinical case; in vitro it enhances replication, not shown to change ribavirin susceptibility alone", CL), ("G", 1634, "R", "ribavirin", "part of a triple mutant seen in a ribavirin-resistant clinical case; in vitro it enhances replication, not shown to change ribavirin susceptibility alone", CL)]),
        ("PMC5049923",
         "The G1634R and Y1320H mutations enhanced viral replication but did not affect ribavirin susceptibility, whereas the K1383N mutation abrogated viral replication and was associated with increased ribavirin sensitivity by affecting the binding activity of the RdRp domain to guanosine-5′-triphosphate (GTP) (Debing et al., 2016b).",
         "ORF1", "HEV ORF1 (RdRp region) numbering as used in the paper", [("G", 1634, "R", "ribavirin", "review of in-vitro work: enhanced replication, no effect on ribavirin susceptibility (associated with treatment failure by enhancing replication)", V), ("Y", 1320, "H", "ribavirin", "review of in-vitro work: enhanced replication, no effect on ribavirin susceptibility", V)]),
    ],
    "ebola": [
        ("PMC7604432",
         "In the context of the infectious virus, the F548S substitution recapitulated the reduced susceptibility phenotype to remdesivir, and potentially showed a marginal decrease in viral fitness compared to wild type.",
         "L", "Ebola virus L polymerase numbering as used in the paper", [("F", 548, "S", "remdesivir", "phenotype assay in the paper: reduced susceptibility, selected in six independent remdesivir-passaged lineages", V)]),
        ("PMC7604432",
         "Aside from the F548S mutation, one other SNV resulted in a T562A mutation, which is also in the F motif; but it was not detected across all six remdesivir-selected lineages.",
         "L", "Ebola virus L polymerase numbering as used in the paper", [("T", 562, "A", "remdesivir", "seen in some remdesivir-selected lineages; no phenotype stated in this sentence", SEL)]),
        ("PMC10375381",
         "A single mutation (Q508R), also identified in previous studies,28 was sufficient for complete resistance to ZMapp and the two competing individual neutralizing components (2G4 and 4G7).",
         "GP", "Ebola virus glycoprotein numbering as used in the paper", [("Q", 508, "R", "ZMapp", "phenotype assay in the paper: sufficient for complete resistance to ZMapp in pseudovirus escape assays", V)]),
    ],
    "mers-cov": [
        ("PMC11196219",
         "We chose four single mutants within the catalytic site (S142G, S142R, S147Y, A171S) and confirmed their nirmatrelvir resistance by reintroducing them into the MERS-CoV-Mpro-Off assay.",
         "Mpro", "MERS-CoV main protease (nsp5) numbering as used in the paper; surrogate-virus assay", [("S", 142, "G", "nirmatrelvir", "assay in the paper: confirmed nirmatrelvir resistance in a surrogate (Mpro-Off) assay", V), ("S", 142, "R", "nirmatrelvir", "assay in the paper: confirmed nirmatrelvir resistance in a surrogate (Mpro-Off) assay", V), ("S", 147, "Y", "nirmatrelvir", "assay in the paper: confirmed nirmatrelvir resistance in a surrogate (Mpro-Off) assay", V), ("A", 171, "S", "nirmatrelvir", "assay in the paper: confirmed nirmatrelvir resistance in a surrogate (Mpro-Off) assay", V)]),
        ("PMC11196219",
         "Therefore, S147Y exhibited the strongest relative resistance to nirmatrelvir, milder resistance to PF-00835231 and GC376, and also increased the inherent ensitrelvir resistance of MERS-CoV-Mpro.",
         "Mpro", "MERS-CoV main protease (nsp5) numbering as used in the paper; surrogate-virus assay", [("S", 147, "Y", "ensitrelvir", "assay in the paper: increased the inherent ensitrelvir resistance of MERS-CoV Mpro", V), ("S", 147, "Y", "PF-00835231", "assay in the paper: milder resistance", V), ("S", 147, "Y", "GC376", "assay in the paper: milder resistance", V)]),
    ],
    "rvfv": [
        ("PMC12624712",
         "A previously reported A1303T mutation in RVFV L protein, located within the same hydrophobic pocket, confers resistance to favipiravir by altering the polymerase fidelity, further supporting this mechanistic interpretation.",
         "L", "RVFV L protein numbering as used in the paper", [("A", 1303, "T", "favipiravir", "stated in the paper (citing earlier work): confers resistance to favipiravir", CL)]),
        ("PMC12624712",
         "For the r548-FdC virus, the I1480V mutation selected in passage 7 conferred apparent complete resistance to the inhibitor, while also increasing viral replication (Figure S12B).",
         "L", "RVFV L protein numbering as used in the paper", [("I", 1480, "V", "2'-FdC", "selected under 2'-FdC passage; the paper reports apparent complete resistance", SEL)]),
        ("PMC12624712",
         "As adaptation progresses, RVFV acquires targeted mutations such as A1180S in motif D and G775R in the NTP entry tunnel, which block 2′-FdC incorporation and prevent its access to the catalytic site, respectively.",
         "L", "RVFV L protein numbering as used in the paper", [("A", 1180, "S", "2'-FdC", "selected under 2'-FdC passage; mechanism proposed in the paper", SEL), ("G", 775, "R", "2'-FdC", "selected under 2'-FdC passage; mechanism proposed in the paper", SEL)]),
        ("PMC12624712",
         "In contrast, the structural analysis of the V2061I mutation in C-terminal domain did not reveal any plausible structural mechanism that could explain its association with resistance to 2′-FdC (Figure S11A–C).",
         "L", "RVFV L protein numbering as used in the paper", [("V", 2061, "I", "2'-FdC", "selected under 2'-FdC passage; associated with resistance in the paper, mechanism unexplained", SEL)]),
        ("PMC12624712",
         "For EIDD-1931, two substitutions (M749I and S790L) lie near the catalytic RdRp (Figures C,D and S10A), while additional substitutions appear in the flexible ENDO and C-terminal regions (Figure S10).",
         "L", "RVFV L protein numbering as used in the paper", [("M", 749, "I", "EIDD-1931", "selected under EIDD-1931 passage; the paper describes a mild resistance phenotype", SEL), ("S", 790, "L", "EIDD-1931", "selected under EIDD-1931 passage; called a resistance mutation in the paper", SEL)]),
        ("PMC12624712",
         "EIDD-1931 selected mutations L144F and V164I in the ENDO domain (the equivalent positions are occupied by isoleucine and valine in SFTSV) (Figure S10A,C,D) sit near the coordination site (residues D111, E125, and K143) of two Mn2+ ions essential for cap-snatching.",
         "L", "RVFV L protein numbering as used in the paper", [("L", 144, "F", "EIDD-1931", "selected under EIDD-1931 passage", SEL), ("V", 164, "I", "EIDD-1931", "selected under EIDD-1931 passage", SEL)]),
    ],
    "poliovirus": [
        ("PMC8593553",
         "PV1_SabinWT2.6 ± 0.04NA33 ± 1I194F>10 (>3.8)NA>54 (>1.6)",
         "VP1", "poliovirus VP1 numbering as used in the paper; value read from the paper's Table 1 (vapendavir column first)", [("I", 194, "F", "vapendavir", "table in the paper: poliovirus 1 (Sabin) variant isolated under vapendavir with EC50 above 10 uM against 2.6 uM for wild type (fold above 3.8)", SEL)]),
    ],
    "influenza-a": [
        ("PMC9254721",
         "Most viruses with a RI/HRI phenotype contained the NA-H275Y substitution (n = 101, 76%) and showed the expected increases in IC50 for oseltamivir and peramivir (Table 1 and Fig. 3A).",
         "NA", "influenza neuraminidase numbering as used in the paper (N1)", [("H", 275, "Y", "oseltamivir", "surveillance isolates in the paper: expected increase in IC50", V), ("H", 275, "Y", "peramivir", "surveillance isolates in the paper: expected increase in IC50", V)]),
        ("PMC9254721",
         "One virus from India had the dual substitution NA-H275Y + NA-G147R/G and displayed a 1376-fold increase in the IC50 for oseltamivir and a 746-fold increase in the IC50 for peramivir",
         "NA", "influenza neuraminidase numbering as used in the paper (N1)", [("G", 147, "R", "oseltamivir", "one virus with H275Y plus this substitution: 1376-fold IC50 increase (a combination, not a standalone call)", V), ("G", 147, "R", "peramivir", "one virus with H275Y plus this substitution: 746-fold IC50 increase (a combination, not a standalone call)", V)]),
        ("PMC6071225",
         "Analysis of the inhibition data (Table 2) revealed that while Ki values are increased only marginally for the I223V and S247N single mutants, H275Y substitution reduces susceptibility to oseltamivir by three orders of magnitude.",
         "NA", "influenza neuraminidase numbering as used in the paper (N1, 2009 pandemic NA)", [("H", 275, "Y", "oseltamivir", "enzyme inhibition assay in the paper: reduces susceptibility by three orders of magnitude", V)]),
        ("PMC6071225",
         "The decrease in sensitivity to oseltamivir conferred by these single mutations alone is moderate, but when combined with the H275Y mutation, the double mutants have a greatly enhanced oseltamivir-resistant phenotype (1733-fold for H275Y/I223V and 7000-fold for H275Y/S247N compared to the recombinant wt virus).",
         "NA", "influenza neuraminidase numbering as used in the paper (N1, 2009 pandemic NA)", [("I", 223, "V", "oseltamivir", "moderate alone; in combination with H275Y 1733-fold (not a standalone call)", V), ("S", 247, "N", "oseltamivir", "moderate alone; in combination with H275Y 7000-fold (not a standalone call)", V)]),
        ("PMC10786730",
         "drug-resistant mutants [e.g., NA/H275Y of A(H5N1) or NA/R292K of A(H7N9) at N2 numbering] have emerged after NAI treatment in some cases [22, 23].",
         "NA", "influenza neuraminidase numbering as used in the paper (R292K at N2 numbering)", [("H", 275, "Y", "neuraminidase inhibitors", "stated in the paper: emerged after neuraminidase-inhibitor treatment in some cases (H5N1)", CL), ("R", 292, "K", "neuraminidase inhibitors", "stated in the paper: emerged after neuraminidase-inhibitor treatment in some cases (H7N9)", CL)]),
        ("PMC10786730",
         "The major amino acid substitution associated with reduced susceptibility to BXA among seasonal influenza viruses is an isoleucine-to-threonine substitution at amino acid position 38 in the PA N-terminal domain (PA/I38T), although isoleucine-to-phenylalanine or -methionine substitutions (PA/I38F or M) can also occur [30, 31].",
         "PA", "influenza polymerase acidic protein (PA) numbering as used in the paper", [("I", 38, "T", "baloxavir", "stated in the paper: the major substitution associated with reduced susceptibility (BXA is baloxavir acid)", CL), ("I", 38, "F", "baloxavir", "stated in the paper: can also occur with reduced susceptibility", CL), ("I", 38, "M", "baloxavir", "stated in the paper: can also occur with reduced susceptibility", CL)]),
        ("PMC6440584",
         "Both PA I38T mutant viruses showed normal inhibition with all four NA inhibitors, but exhibited 49- and 68-fold higher IC50 values to baloxavir compared with the median IC50 value of A(H3N2) viruses isolated in the 2018/19 influenza season in Japan.",
         "PA", "influenza polymerase acidic protein (PA) numbering as used in the paper", [("I", 38, "T", "baloxavir", "phenotype assay in the paper (two A(H3N2) isolates): 49- and 68-fold higher IC50", V)]),
    ],
}


def raw_xml(pmcid: str) -> bytes:
    cache = ROOT / ".cache" / f"{pmcid}.xml"
    if cache.is_file():
        return cache.read_bytes()
    raw = urllib.request.urlopen(EFETCH + pmcid[3:], timeout=60).read()
    cache.parent.mkdir(exist_ok=True)
    cache.write_bytes(raw)
    return raw


def article_text(pmcid: str) -> str:
    body = ET.fromstring(raw_xml(pmcid)).find(".//body")
    return " ".join(re.sub(r"\s+", " ", "".join(p.itertext())).strip() for p in body.iter("p"))


def paper_meta(pmcid: str) -> dict:
    """Citation and licence read from the article's own metadata, never typed."""
    root = ET.fromstring(raw_xml(pmcid))
    ids = {e.get("pub-id-type"): e.text for e in root.iter("article-id")}
    names = [a.findtext("surname") or "" for a in root.iterfind('.//contrib[@contrib-type="author"]/name')]
    year = root.findtext(".//pub-date/year") or ""
    href = ""
    for lic in root.iter("license"):
        href = next((v for k, v in lic.attrib.items() if "href" in k), "") or "".join(lic.itertext())
        break
    m = re.search(r"creativecommons\.org/licenses/([a-z-]+/[0-9.]+)", href)
    licence = LICENCES.get(m.group(1), f"see {href.strip()[:60]}") if m else "licence not stated in the article metadata"
    title = re.sub(r"\s+", " ", "".join(root.find(".//article-title").itertext())).strip()
    who = (names[0] + " et al.") if len(names) > 1 else (names[0] if names else "Anonymous")
    cite = f"{who} {title}. {root.findtext('.//journal-title') or ''} {year}. PMID {ids.get('pmid', '?')}, doi:{ids.get('doi', '?')}"
    return {"cite": cite, "licence": licence + " (article text)"}


def holds(quote: str, wt: str, pos: int, alt: str) -> bool:
    """The quote names this substitution: 'T184A' or 'rtT184S'; a slash list after the position ('T184A/C/F', 'M250 I/L/V'); or 'A181 V or T'."""
    if f"{wt}{pos}{alt}" in quote:
        return True
    for m in re.finditer(rf"{wt}{pos}\s?([A-Z](?:/[A-Z])+)", quote):
        if alt in m.group(1).split("/"):
            return True
    for m in re.finditer(rf"{wt}{pos}\s?([A-Z]) or ([A-Z])", quote):
        if alt in m.groups():
            return True
    return False


def build(pathogen: str):
    rows, quotes = [], []
    today = date.today().isoformat()
    for pmcid, quote, target, numbering, subs in SPECS[pathogen]:
        if quote not in article_text(pmcid):
            raise SystemExit(f"quote not found verbatim in {pmcid}: {quote[:80]}")
        p = paper_meta(pmcid)
        for wt, pos, alts, drug, effect, tier in subs:
            for alt in alts:
                if not holds(quote, wt, pos, alt):
                    raise SystemExit(f"{wt}{pos}{alt} is not in its quote: {quote[:80]}")
                mid = f"{target}:{wt}{pos}{alt}@{drug}"
                quotes.append(dict(marker_id=mid, pmcid=pmcid, quote=quote))
                prior = next((r for r in rows if r["marker_id"] == mid), None)
                if prior:      # a second paper naming the same marker corroborates it; the stronger evidence tier (and its wording) is kept
                    if TIER_ORDER.index(tier) < TIER_ORDER.index(prior["evidence"]):
                        prior["evidence"], prior["effect"] = tier, effect
                    prior["source"] += f" | also: {p['cite']}; https://www.ncbi.nlm.nih.gov/pmc/articles/{pmcid}/"
                    if p["licence"] not in prior["licence"]:
                        prior["licence"] += f"; {p['licence']}"
                    continue
                rows.append(dict(marker_id=mid, target_id=target, position=pos, wildtype=wt, alt=alt, drug=drug, effect=effect, evidence=tier,
                                 source=f"{p['cite']}; numbering: {numbering}; https://www.ncbi.nlm.nih.gov/pmc/articles/{pmcid}/",
                                 licence=p["licence"], status="draft", fetched=today))
    return rows, quotes


def write(pathogen: str):
    rows, quotes = build(pathogen)
    d = ROOT / "genosuv" / "data" / "amr" / pathogen
    d.mkdir(parents=True, exist_ok=True)
    cols = ["marker_id", "target_id", "position", "wildtype", "alt", "drug", "effect", "evidence", "source", "licence", "status", "fetched"]
    (d / "markers.tsv").write_text("\n".join(["\t".join(cols)] + ["\t".join(str(r[c]) for c in cols) for r in rows]) + "\n", encoding="utf-8")
    (d / "evidence_quotes.tsv").write_text("\n".join(["marker_id\tpmcid\tquote"] + [f"{q['marker_id']}\t{q['pmcid']}\t{q['quote']}" for q in quotes]) + "\n", encoding="utf-8")
    papers = sorted({q["pmcid"] for q in quotes})
    lines = [f"# Antiviral drug-target catalogue for {pathogen}", "",
             f"- Source: {len(papers)} open-access papers, read in full text through NCBI efetch (db=pmc) by `tools/build_literature_catalogue.py {pathogen}`.",
             "  Citation and licence come from each article's own metadata and appear in every row's `source` and `licence` columns."]
    for pm in papers:
        m = paper_meta(pm)
        lines.append(f"  - {pm}: {m['cite']} ({m['licence']})")
    lines += ["", f"- Rows: {len(rows)}, all `draft`. Every row has its sentence(s) in `evidence_quotes.tsv`; the build stops if a quote is not found verbatim in",
              "  its paper or does not contain the substitution. A marker named by two or more papers keeps the strongest evidence tier and lists them all.",
              "- Numbering: as stated in each paper and recorded in each row's `source` (it differs between papers and between strains; check it before comparing positions).",
              "- Covers only what these papers state. It is NOT a complete catalogue: positions and combinations they do not mention are missing,",
              "  and a review's list is secondary evidence.",
              "- Evidence tiers are the paper's own: `clinical` (seen in treated patients or by genotypic analysis), `in_vitro_phenotype` (a phenotype assay),",
              "  `structural_inference` (a binding calculation), `catalogue_listed` (named as drug-associated, or 'may reduce susceptibility', without data of its own).",
              "- Rows marked as a companion, a background or part of a combination are not standalone calls; read `effect`.",
              "- Licence: rows are facts with citations. The quoted sentences keep their papers' licences; a non-commercial licence is shown in the row's `licence`.",
              "", "Variation at a drug-target site is not resistance. This catalogue says where to look, not what a drug will do.", ""]
    (d / "SOURCES.md").write_text("\n".join(lines), encoding="utf-8")
    print(f"{pathogen}: {len(rows)} draft rows from {len({q['pmcid'] for q in quotes})} papers")


if __name__ == "__main__":
    write(sys.argv[1] if len(sys.argv) > 1 else "hbv")
