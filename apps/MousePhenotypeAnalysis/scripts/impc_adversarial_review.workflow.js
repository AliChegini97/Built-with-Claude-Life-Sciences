export const meta = {
  name: 'impc-adversarial-review',
  description: 'Adversarial multi-agent assessment of using IMPC for the AML mitochondrial-essentiality project, with a verified literature review',
  phases: [
    { title: 'Positions', detail: 'independent proponent / skeptic / dataset-utility / integration takes' },
    { title: 'Literature', detail: 'multi-angle scouts for similar high-impact peer-reviewed work' },
    { title: 'Adversarial verify', detail: 'refute recommendations; fact-check every cited paper' },
    { title: 'Synthesis', detail: 'single synthesizer produces the final assessment' },
  ],
}

// ------------------------------------------------------------------ shared context
const CONTEXT = `
PROJECT CONTEXT (PhD, Schimmer lab, Univ. of Toronto — computational side only):
Goal: find genes that are VARIABLY / SELECTIVELY ESSENTIAL in Acute Myeloid Leukemia (AML)
myeloid cell lines — essential in a SUBSET of lines, not pan-essential — from DepMap CRISPR
gene-effect screens, then follow the biology. Leading hits: mitochondrial translation, the
mitoribosome, and mitochondrial aminoacyl-tRNA synthetases (mt-aaRSs). Flagship gene: RARS2
(validation panel YARS2/FARS2/EARS2/NARS2). Enrichment over GO + MitoCarta3.

SUBTLETY THAT DEFINES THE PROJECT: raw variance != selective essentiality. Pan-essential genes
that swing "lethal vs more-lethal" are NOT hits. A true hit CROSSES THE BOUNDARY: ~0
(non-essential) in some lines, ~ -1 (essential) in others.

ALREADY IN THE REPO (for integration): DepMap 25Q3/26Q1 CRISPRGeneEffect (integrated Broad+Sanger,
cell-lines x genes, Chronos gene-effect ~0 non-ess / ~ -1 ess); a variably-essential engine with
boundary/PCA/likelihood/ML methods; a NormLRT strongly-selective-dependency caller; and a
gene-constraint app relating essentiality tiers to gnomAD LOEUF/pLI and GeneBayes s_het, ClinGen
dosage, Gene2Phenotype allelic requirement. Apps hand off via files (data/interim, data/processed),
never by importing each other.

THE NEW RESOURCE — IMPC (International Mouse Phenotyping Consortium), Data Release 24.0 (Mar 2026),
downloaded to data/raw/impc/. Genome-wide single-gene mouse knockouts phenotyped on a standardized
pipeline (IMPReSS). ~9,600 genes phenotyped (~half the genome). The 24 analysis-ready CSV files:
  * statistical-results-ALL.csv.gz (538MB; every gene x parameter x zygosity x centre stat result, sig & non-sig; 70 cols)
  * genotype-phenotype-assertions-{ALL,IMPC,3I,EUROPHENOME,MGP}.csv.gz (significant gene->MP calls; 27 cols)
  * viability.csv.gz (KO line -> lethal/subviable/viable; the mouse ESSENTIALITY screen; ~9,162 rows, 27 cols)
  * fertility-{1-summary,2-conflicting,3-detailed}.csv.gz (reproductive essentiality)
  * gene-mp-association-{1,2}.csv.gz (gene <-> top-level MP term; per-gene viability-by-centre)
  * phenotypeHitsPer{Gene,Line,Parameter,Procedure}.csv.gz + procedureCompletenessAndPhenotypeHits.csv.gz (hit rollups / coverage)
  * laczExpression.csv.gz (adult LacZ tissue expression; 98 cols)
  * data-overview-* and hits-per-top-mp-* (release-level summaries)

ESTABLISHED FACTS & CAVEATS (already researched, cross-verified against primary sources — treat as
given, build on them; you may still challenge them):
  - Cacheiro et al. 2020 Nat Commun (PMID 32005800) = the key precedent. FUSIL framework integrates
    IMPC viability + human cell-line essentiality (DepMap Avana, essential = gene-effect <= -0.45)
    into 5 bins: Cellular Lethal (CL, mouse-lethal & cell-essential ~413), Developmental Lethal
    (DL, mouse-lethal but cell-NON-essential ~764), Subviable ~421, Viable-w-Phenotype ~1867,
    Viable-Normal ~318 (4,446 one-to-one orthologs). Only ~35% of mouse-lethal genes are
    cell-essential; ~65% are DL (invisible to cell lines). Mendelian/developmental genes enrich in DL.
  - Dickinson 2016 Nature (PMID 27626380): ~1/3 of mammalian genes essential.
  - Cacheiro & Smedley 2023 Mamm Genome (PMID 36897351); Cacheiro 2024 Genet Med (PMID 38629401);
    Karczewski 2020 gnomAD (PMID 32461654, pLI/LOEUF).
  - MAJOR LIMITATION 1: germline one-gene KO gives a SINGLE viable/lethal call; it CANNOT express
    "essential in a subset of AML lines" — the core of this project's selectivity thesis. IMPC is
    best positioned as orthogonal in-vivo confirmation + a pan-essential FILTER, not a selectivity metric.
  - MAJOR LIMITATION 2: mt-aaRS / OXPHOS germline KOs are generally embryonic-lethal; NO mouse Rars2
    KO exists (zebrafish morpholino only). Conditional models exist for DARS2/FARS2/HARS2. So for the
    mito panel IMPC likely yields at most a "lethal" call — informative but not selective.
  - Ortholog mapping: Cacheiro kept only high-quality 1:1 mouse-human orthologs (HCOP score>=5) -> big
    attrition. C57BL/6N background carries the rd8/Crb1 retinal-degeneration confounder.
`;

// ------------------------------------------------------------------ schemas
const POSITION_SCHEMA = {
  type: 'object', additionalProperties: false,
  properties: {
    thesis: { type: 'string' },
    strongest_points: { type: 'array', items: { type: 'string' } },
    key_risks_or_caveats: { type: 'array', items: { type: 'string' } },
    concrete_recommendations: { type: 'array', items: { type: 'string' } },
    verdict_one_line: { type: 'string' },
  },
  required: ['thesis', 'strongest_points', 'key_risks_or_caveats', 'concrete_recommendations', 'verdict_one_line'],
};

const DATASET_RANK_SCHEMA = {
  type: 'object', additionalProperties: false,
  properties: {
    rankings: {
      type: 'array',
      items: {
        type: 'object', additionalProperties: false,
        properties: {
          file: { type: 'string' },
          tier: { type: 'string', enum: ['High', 'Medium', 'Low', 'Skip'] },
          use_case: { type: 'string' },
          rationale: { type: 'string' },
        },
        required: ['file', 'tier', 'use_case', 'rationale'],
      },
    },
    top_pick: { type: 'string' },
    notes: { type: 'string' },
  },
  required: ['rankings', 'top_pick', 'notes'],
};

const INTEGRATION_SCHEMA = {
  type: 'object', additionalProperties: false,
  properties: {
    join_strategy: { type: 'string' },
    pipeline_steps: { type: 'array', items: { type: 'string' } },
    concrete_deliverables: { type: 'array', items: { type: 'string' } },
    reuse_of_existing_repo: { type: 'string' },
    biggest_feasibility_risk: { type: 'string' },
  },
  required: ['join_strategy', 'pipeline_steps', 'concrete_deliverables', 'reuse_of_existing_repo', 'biggest_feasibility_risk'],
};

const LIT_SCHEMA = {
  type: 'object', additionalProperties: false,
  properties: {
    search_angle: { type: 'string' },
    papers: {
      type: 'array',
      items: {
        type: 'object', additionalProperties: false,
        properties: {
          citation: { type: 'string' },
          year: { type: 'string' },
          venue: { type: 'string' },
          doi_or_pmid: { type: 'string' },
          why_relevant: { type: 'string' },
          approx_impact: { type: 'string' },
        },
        required: ['citation', 'year', 'venue', 'doi_or_pmid', 'why_relevant', 'approx_impact'],
      },
    },
  },
  required: ['search_angle', 'papers'],
};

const PAPER_VERDICT_SCHEMA = {
  type: 'object', additionalProperties: false,
  properties: {
    citation: { type: 'string' },
    exists: { type: 'string', enum: ['CONFIRMED', 'UNCONFIRMED', 'FABRICATED'] },
    relevance: { type: 'string', enum: ['High', 'Medium', 'Low'] },
    impact: { type: 'string' },
    corrected_citation: { type: 'string' },
    one_line_relevance: { type: 'string' },
  },
  required: ['citation', 'exists', 'relevance', 'impact', 'corrected_citation', 'one_line_relevance'],
};

const VERDICT_SCHEMA = {
  type: 'object', additionalProperties: false,
  properties: {
    target: { type: 'string' },
    verdict: { type: 'string', enum: ['HOLDS', 'PARTLY_HOLDS', 'REFUTED'] },
    strongest_objection: { type: 'string' },
    what_survives: { type: 'string' },
  },
  required: ['target', 'verdict', 'strongest_objection', 'what_survives'],
};

// ------------------------------------------------------------------ helpers
function dedupe(papers) {
  const seen = new Set();
  const out = [];
  for (const p of papers) {
    if (!p) continue;
    const key = String(p.doi_or_pmid || p.citation || '').toLowerCase().replace(/\s+/g, ' ').trim();
    if (key && !seen.has(key)) { seen.add(key); out.push(p); }
  }
  return out;
}
function shortId(s) { return String(s || '').slice(0, 40); }

// ------------------------------------------------------------------ Phase 1: positions
phase('Positions');
const positions = await parallel([
  () => agent(CONTEXT + `
YOUR ROLE: PROPONENT. Make the strongest evidence-based case FOR using IMPC in this project.
Where is it genuinely additive (not redundant with DepMap/gnomAD already in the repo)? What
concrete analyses become possible? Be specific and honest — a weak proponent case helps no one.`,
    { label: 'proponent', phase: 'Positions', schema: POSITION_SCHEMA }),

  () => agent(CONTEXT + `
YOUR ROLE: SKEPTIC / ADVERSARY. Make the strongest case AGAINST (or for tightly limiting) IMPC here.
Attack: redundancy with what's in the repo, the germline-KO-cannot-express-selectivity problem, the
mito-panel-is-lethal problem, ortholog-mapping attrition, coverage gaps, effort-vs-payoff, and any
way IMPC could MISLEAD the variably-essential analysis. Try to find fatal objections.`,
    { label: 'skeptic', phase: 'Positions', schema: POSITION_SCHEMA }),

  () => agent(CONTEXT + `
YOUR ROLE: DATASET-UTILITY ANALYST. Rank EACH of the ~24 IMPC files (list them by name) into tiers
High/Medium/Low/Skip FOR THIS SPECIFIC PROJECT (variably-essential AML mito genes), each with a
concrete use_case and rationale. Name the single top_pick. Consider viability (essentiality),
statistical-results-ALL, genotype-phenotype-assertions, metabolic-parameter subsets of the stats,
fertility, laczExpression, phenotypeHitsPerGene, and the overview/rollup files.`,
    { label: 'dataset-utility', phase: 'Positions', schema: DATASET_RANK_SCHEMA }),

  () => agent(CONTEXT + `
YOUR ROLE: INTEGRATION ARCHITECT. Design the concrete integration of IMPC into THIS repo. Specify the
join_strategy (mouse marker_symbol / MGI id -> human gene symbol; ortholog source), pipeline_steps
(cleaning -> ortholog map -> concordance table), concrete_deliverables (tables/figures, e.g. a
FUSIL-style CL/DL cross-tab of DepMap essentiality x IMPC viability x gnomAD constraint, restricted to
the myeloid/mito context), how it reuses existing repo outputs (DepMapVariablyEssential tables,
gene_constraint), and the biggest feasibility risk. Be concrete enough to hand to an engineer.`,
    { label: 'integration', phase: 'Positions', schema: INTEGRATION_SCHEMA }),
]);

// ------------------------------------------------------------------ Phase 2: literature scouts
phase('Literature');
const ANGLES = [
  { key: 'cross-species-essentiality', ask: 'peer-reviewed high-impact papers integrating MOUSE (IMPC) essentiality with HUMAN cell-line essentiality (DepMap/Project Score) and/or human genetic constraint (gnomAD pLI/LOEUF, s_het). FUSIL, cellular vs organismal essentiality, essential-gene catalogues.' },
  { key: 'impc-disease-gene-discovery', ask: 'high-impact papers using IMPC phenotypes/viability for HUMAN DISEASE-GENE discovery, Mendelian/developmental disorder gene prioritization, IMPC+Monarch/PhenoDigm, embryonic lethality and human disease.' },
  { key: 'mito-aaRS-essentiality', ask: 'papers on MITOCHONDRIAL translation / mt-aaRS / mitoribosome gene essentiality and dependency in CANCER (esp. AML/leukemia) from CRISPR screens, and mouse models of mt-aaRS / OXPHOS genes (RARS2, DARS2, FARS2, EARS2, NARS2, YARS2).' },
  { key: 'selective-dependency-methods', ask: 'high-impact methods papers on SELECTIVE / variable gene dependency and essentiality from large CRISPR screens (DepMap Achilles, Sanger Score), and cross-resource validation of cancer dependencies with orthogonal in-vivo or genetic evidence.' },
];
const litRaw = await parallel(ANGLES.map(a => () => agent(CONTEXT + `
YOUR ROLE: LITERATURE SCOUT for the angle "${a.key}". Use WebSearch/WebFetch (load them via ToolSearch
"select:WebSearch,WebFetch" first) to find SIMILAR, PEER-REVIEWED, HIGH-IMPACT articles: ${a.ask}
Return 4-8 real papers. For EACH give an accurate citation, year, venue, and a REAL doi_or_pmid you
actually saw (do not invent identifiers — if unsure, say "unverified"), why_relevant to this project,
and approx_impact (journal tier / citation heft). Prioritise Nature/Cell/NAR/Nat Commun/Nat Genet/
Cancer Cell/Blood and similar. Avoid duplicates of the already-known set (Cacheiro 2020/2023/2024,
Dickinson 2016, Karczewski 2020) unless central — instead find ADDITIONAL work.`,
  { label: 'lit:' + a.key, phase: 'Literature', schema: LIT_SCHEMA })));

const papers = dedupe(litRaw.filter(Boolean).flatMap(r => (r.papers || []))).slice(0, 18);
log(`literature: ${papers.length} unique candidate papers to fact-check`);

// ------------------------------------------------------------------ Phase 3: adversarial verification
phase('Adversarial verify');
const paperVerdicts = await parallel(papers.map(p => () => agent(`
Fact-check ONE cited paper for a literature review. Use WebSearch/WebFetch (load via ToolSearch
"select:WebSearch,WebFetch") to VERIFY it exists and is correctly cited, then judge relevance and impact.
CITATION: ${p.citation}
CLAIMED venue/year/id: ${p.venue} / ${p.year} / ${p.doi_or_pmid}
CLAIMED relevance: ${p.why_relevant}
Determine: exists (CONFIRMED if you find it on PubMed/publisher/Scholar; FABRICATED if it does not exist;
UNCONFIRMED if you cannot tell). Give the corrected_citation (fix author/year/venue/DOI if wrong),
relevance (High/Medium/Low) to a project on variably-essential AML mitochondrial genes integrating
DepMap + gnomAD + IMPC, an impact note, and a one_line_relevance. Be strict — do not confirm a paper
you cannot actually find.`,
  { label: 'verify:' + shortId(p.citation), phase: 'Adversarial verify', schema: PAPER_VERDICT_SCHEMA })
));

const redteam = await parallel([
  () => agent(CONTEXT + `
YOUR ROLE: RED TEAM the DATASET-UTILITY ranking below. Try to REFUTE its High-tier picks and its
top_pick — are any actually redundant, misleading, or impractical here? What did it over- or
under-rate? State the strongest objection and what survives it.
RANKING JSON: ${JSON.stringify(positions[2])}`,
    { label: 'redteam:datasets', phase: 'Adversarial verify', schema: VERDICT_SCHEMA }),
  () => agent(CONTEXT + `
YOUR ROLE: RED TEAM the INTEGRATION design below. Attack feasibility: ortholog-mapping attrition,
whether the FUSIL-style cross-tab actually adds signal for the MYELOID/mito question (vs Cacheiro's
genome-wide result), sample-size/coverage of mito genes with mouse viability calls, and whether the
deliverables would survive peer review. Strongest objection + what survives.
INTEGRATION JSON: ${JSON.stringify(positions[3])}`,
    { label: 'redteam:integration', phase: 'Adversarial verify', schema: VERDICT_SCHEMA }),
]);

// ------------------------------------------------------------------ Phase 4: synthesis
phase('Synthesis');
const confirmedPapers = paperVerdicts.filter(Boolean).filter(v => v.exists === 'CONFIRMED');
const synthesis = await agent(CONTEXT + `
YOUR ROLE: SYNTHESIZER. Write the FINAL assessment as polished GitHub-flavored MARKDOWN (no backticks
fencing the whole thing) suitable to drop into a PhD repo doc titled "Assessment: Using IMPC for this
project". Integrate the adversarial inputs below into a balanced, decisive verdict. Required sections:

1. **Verdict** — a clear GO / GO-WITH-LIMITS / NO-GO recommendation with a one-paragraph justification,
   explicitly resolving the proponent vs skeptic tension.
2. **What IMPC genuinely adds (and what it does NOT)** — orthogonal in-vivo essentiality + FUSIL-style
   CL/DL filter; be explicit that it cannot supply a *selectivity* metric.
3. **Which IMPC datasets to use** — a ranked table (High/Medium/Low/Skip) with use-cases, reconciled
   with the red-team objections.
4. **How to integrate** — concrete pipeline (join key, steps, deliverables), reusing existing repo
   outputs (DepMapVariablyEssential tables, gene_constraint gnomAD/s_het), reconciled with the
   integration red-team.
5. **Application to the flagship genes** — what IMPC can/can't say about RARS2 and the mt-aaRS panel.
6. **Risks & mitigations** — ortholog attrition, germline-vs-selective, mito lethality, coverage, strain.
7. **Similar high-impact peer-reviewed work** — a table of the VERIFIED papers only (citation, venue/year,
   why relevant). Do NOT include any paper not in the confirmed list. Note count of unverified/rejected.
8. **Recommended next steps** — 3-6 concrete actions mapped to the app's planned scripts.

Keep it rigorous and citation-accurate. Prefer specific numbers. Be honest about weaknesses.

=== PROPONENT ===\n${JSON.stringify(positions[0])}
=== SKEPTIC ===\n${JSON.stringify(positions[1])}
=== DATASET RANKING ===\n${JSON.stringify(positions[2])}
=== INTEGRATION ===\n${JSON.stringify(positions[3])}
=== RED TEAM (datasets, integration) ===\n${JSON.stringify(redteam)}
=== VERIFIED PAPERS (use ONLY these in the literature table) ===\n${JSON.stringify(confirmedPapers)}
=== ALL PAPER VERDICTS (for the unverified/rejected count) ===\n${JSON.stringify(paperVerdicts.filter(Boolean).map(v => ({c: v.citation, exists: v.exists, rel: v.relevance})))}
`, { label: 'synthesizer', phase: 'Synthesis', effort: 'high' });

return {
  synthesis,
  positions: { proponent: positions[0], skeptic: positions[1], datasetRanking: positions[2], integration: positions[3] },
  redteam,
  paperVerdicts: paperVerdicts.filter(Boolean),
  confirmedPaperCount: confirmedPapers.length,
  totalPaperCandidates: papers.length,
};
