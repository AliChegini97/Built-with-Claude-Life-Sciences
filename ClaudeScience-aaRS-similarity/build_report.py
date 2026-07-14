#!/usr/bin/env python
"""Assemble the self-contained aaRS cyto/mito similarity HTML report."""
import base64, json, pickle, html, datetime

b64 = pickle.load(open("handoff/figs_b64.pkl","rb"))
tables = json.load(open("handoff/report_tables.json"))
summ = json.load(open("handoff/family_summary.json"))
extr = json.load(open("handoff/memo_extracts.json"))

def img(fn, alt, cap, width="100%"):
    return (f'<figure><img src="data:image/png;base64,{b64[fn]}" alt="{html.escape(alt)}" style="width:{width}">'
            f'<figcaption>{cap}</figcaption></figure>')

DATE = datetime.date.today().isoformat()

CSS = """
:root{--ink:#1a1a1a;--mut:#5a5a5a;--line:#e0e0e0;--accent:#8a1414;--accent2:#144a8a;
--bg:#ffffff;--soft:#f7f7f5;--warn:#8a5a14;--good:#1a6a3a;--box:#f0f4f8;}
*{box-sizing:border-box}
body{font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;
color:var(--ink);line-height:1.62;max-width:960px;margin:0 auto;padding:48px 32px 120px;background:var(--bg);
font-size:16px;-webkit-font-smoothing:antialiased}
h1{font-size:30px;line-height:1.25;margin:0 0 6px;letter-spacing:-0.01em}
h2{font-size:23px;margin:52px 0 14px;padding-bottom:8px;border-bottom:2px solid var(--ink);letter-spacing:-0.01em}
h3{font-size:18.5px;margin:34px 0 10px;color:var(--accent2)}
h4{font-size:16px;margin:22px 0 6px;color:var(--mut);text-transform:uppercase;letter-spacing:0.05em;font-weight:700}
p{margin:11px 0}
a{color:var(--accent2)}
.sub{color:var(--mut);font-size:15px;margin:0 0 4px}
.byline{color:var(--mut);font-size:13.5px;margin:2px 0 0}
code{background:var(--soft);padding:1px 5px;border-radius:3px;font-size:13.5px;
font-family:"SF Mono",SFMono-Regular,Consolas,monospace}
figure{margin:22px 0;padding:0;text-align:center}
figure img{border:1px solid var(--line);border-radius:6px;box-shadow:0 1px 4px rgba(0,0,0,0.06)}
figcaption{font-size:13.5px;color:var(--mut);margin-top:9px;text-align:left;line-height:1.5}
table.data{border-collapse:collapse;width:100%;margin:18px 0;font-size:13px}
table.data th{background:var(--ink);color:#fff;padding:7px 8px;text-align:left;font-weight:600;font-size:12px;white-space:nowrap}
table.data td{padding:6px 8px;border-bottom:1px solid var(--line);white-space:nowrap}
table.data tbody tr:nth-child(even){background:var(--soft)}
tr.primaryrow{background:#fbeeee!important}
tr.primaryrow td{border-bottom:1px solid #e8cccc}
.tag{background:var(--accent);color:#fff;font-size:9.5px;padding:1px 5px;border-radius:8px;
vertical-align:middle;letter-spacing:0.04em;font-weight:700}
.tocwrap{background:var(--soft);border:1px solid var(--line);border-radius:8px;padding:16px 22px;margin:26px 0}
.tocwrap ol{margin:6px 0;padding-left:22px}.tocwrap li{margin:3px 0;font-size:14.5px}
.callout{border-left:4px solid var(--accent2);background:var(--box);padding:14px 18px;margin:20px 0;border-radius:0 6px 6px 0}
.callout.warn{border-left-color:var(--warn);background:#fbf6ee}
.callout.verdict{border-left-color:var(--accent);background:#fbeeee}
.callout.guard{border-left-color:var(--good);background:#eef7f0}
.callout h4{margin-top:0;color:inherit}
.kpi{display:flex;flex-wrap:wrap;gap:12px;margin:22px 0}
.kpi .card{flex:1 1 150px;background:var(--soft);border:1px solid var(--line);border-radius:8px;padding:12px 14px}
.kpi .card .n{font-size:22px;font-weight:700;letter-spacing:-0.01em}
.kpi .card .l{font-size:12px;color:var(--mut);margin-top:2px;line-height:1.35}
.muted{color:var(--mut)}
.small{font-size:13px}
hr{border:none;border-top:1px solid var(--line);margin:34px 0}
ul.tight{margin:8px 0;padding-left:22px}ul.tight li{margin:4px 0}
.foot{color:var(--mut);font-size:12.5px;margin-top:60px;border-top:1px solid var(--line);padding-top:16px}
.eq{background:var(--soft);border:1px solid var(--line);border-radius:6px;padding:8px 14px;font-family:"SF Mono",monospace;font-size:13.5px;margin:12px 0;display:inline-block}
"""

MT = tables["main_table"]; EXC = tables["exc_table"]; P4 = tables["p4_table"]

BODY = f"""
<h1>Cytosolic and mitochondrial aminoacyl-tRNA synthetases: a similarity analysis of the 17 human same-specificity pairs</h1>
<p class="sub">Structural-genomics evaluation of whether cytosolic aaRS could scaffold the function of their mitochondrial paralogs, with the RARS1/RARS2 pair as the primary case</p>
<p class="byline">Computational / dry-lab analysis · DepMap 24Q4 (Chronos) · AlphaFold DB v6 · UniProt · InterPro · {DATE}</p>

<div class="callout guard">
<h4>The interpretive frame this whole report is read through</h4>
<p style="margin:6px 0"><b>Similarity is not compensation.</b> Every cytosolic/mitochondrial same-specificity pair is a pair of <i>homologs</i> — they descend from a common ancestral synthetase and share a catalytic core <b>by descent</b>. A conserved active site is therefore the <i>expected</i> baseline, present in every pair whether or not compensation ever occurs; it is scaffolding, never evidence that one enzyme can cover for the other. Throughout this report, high similarity establishes only that a cytosolic enzyme <i>retains the machinery</i> to perform its chemistry — it is a necessary precondition, not a demonstration. The two genuinely informative signals are (1) <b>where and how much</b> a pair diverges, especially at the tRNA-recognition surface relative to its conserved core, and (2) the <b>functional buffering test</b> (Part IV), which asks directly whether the cytosolic partner's abundance tracks reduced dependence on the mitochondrial gene.</p>
</div>

<div class="tocwrap">
<b>Contents</b>
<ol>
<li><a href="#summary">Executive summary &amp; the RARS1/RARS2 verdict</a></li>
<li><a href="#design">Study design, roster &amp; four guardrails</a></li>
<li><a href="#part1">Part I — Sequence similarity</a></li>
<li><a href="#part2">Part II — Structural similarity (TM-align)</a></li>
<li><a href="#part3a">Part III(a) — Catalytic active-site conservation</a></li>
<li><a href="#part3b">Part III(b) — tRNA-binding interface comparison</a></li>
<li><a href="#part4">Part IV — Compensation: localization &amp; DepMap buffering</a></li>
<li><a href="#synthesis">Integrated synthesis: is RARS1→RARS2 compensation plausible?</a></li>
<li><a href="#methods">Methods, assumptions register &amp; limitations</a></li>
<li><a href="#artifacts">Artifact index (audit trail)</a></li>
</ol>
</div>

<h2 id="summary">1 · Executive summary</h2>
<p>Human cells run two parallel translation systems — cytosolic and mitochondrial — each with its own set of aminoacyl-tRNA synthetases (aaRS). For most amino acids the two compartments use <b>different genes</b> that are nonetheless <b>homologs</b> (e.g. cytosolic <code>RARS1</code> and mitochondrial <code>RARS2</code> both charge tRNA with arginine). This raises a clinically motivated question: when a mitochondrial aaRS is lost or inhibited, can its cytosolic counterpart partially cover for it? We characterised all {summ['n_enzymes']} human aaRS, identified the {summ['n_pairs_same_specificity']} same-specificity cytosolic/mitochondrial pairs, and evaluated the RARS1/RARS2 pair in depth across four levels of evidence: sequence, structure, active-site chemistry, and the tRNA-recognition interface — culminating in a direct functional test in the DepMap cancer-dependency data.</p>

<div class="kpi">
<div class="card"><div class="n">100%</div><div class="l">RARS1/RARS2 catalytic-residue identity (HIGH + KMSKS); constellation RMSD 1.0&nbsp;Å — the conserved core scaffolding</div></div>
<div class="card"><div class="n">0.85</div><div class="l">RARS1/RARS2 catalytic-domain TM-score — same fold, high structural conservation</div></div>
<div class="card"><div class="n">ρ = +0.10</div><div class="l">RARS1 expr. vs RARS2 dependency, <b>myeloid</b> panel — <b>not significant</b> (p = 0.53)</div></div>
<div class="card"><div class="n">0 / 17</div><div class="l">pairs with FDR-significant buffering in myeloid or AML lines</div></div>
</div>

<div class="callout verdict">
<h4>The RARS1/RARS2 verdict</h4>
<p style="margin:6px 0"><b>The similarity analyses are consistent with RARS1 <i>retaining the machinery</i> to charge tRNA<sup>Arg</sup>, but they provide no positive evidence of compensation — and the one direct functional test is negative.</b> RARS1 and RARS2 share a strongly conserved catalytic core (100% active-site-residue identity, catalytic TM 0.85) — exactly what descent predicts, and therefore scaffolding rather than a compensation signal. Their tRNA-binding surface is, if anything, <i>more</i> conserved than in most other pairs (the 4th-lowest interface remodeling of 16), and RARS1 is predicted firmly cytosolic with no cryptic mitochondrial-import signal. Most decisively, in the DepMap 24Q4 data the cytosolic RARS1 expression level shows <b>no significant association with reduced RARS2 dependency in myeloid (ρ = +0.10, p = 0.53) or AML (ρ = +0.06, p = 0.76) cell lines</b>. A small positive pan-cancer correlation exists but collapses to null once global dependency structure and RARS2's own expression are controlled — i.e. it is confounding, not buffering. <b>Net: the hypothesis that cytosolic RARS1 buffers loss of mitochondrial RARS2 is not supported by these data at the population level.</b> This does not exclude line-specific or conditional compensation, and a positive correlation, had we found one, would have been correlational rather than causal.</p>
</div>

<h2 id="design">2 · Study design, roster &amp; guardrails</h2>
<p>The {summ['n_enzymes']} canonical human aaRS split into <b>20 cytosolic</b> (including the bifunctional <code>EPRS1</code> Glu-Pro fusion and the <code>FARSA</code>/<code>FARSB</code> α/β subunits) and <b>17 mitochondrial</b> enzymes. Pairing by amino-acid specificity yields <b>{summ['n_pairs_same_specificity']} same-specificity cytosolic/mitochondrial pairs</b>. Four cases are handled explicitly rather than forced into the pairwise comparison:</p>
{EXC}
<p>Enzymes are assigned to the two mechanistically distinct aaRS classes — <b>Class I</b> (Rossmann-fold catalytic domain; HIGH and KMSKS motifs) and <b>Class II</b> (antiparallel-β catalytic domain; motifs 1–3). The RARS1/RARS2 pair is <b>Class I</b> (arginine).</p>

<h4>The four guardrails, applied everywhere</h4>
<ul class="tight">
<li><b>#1 Similarity ≠ compensation.</b> Conserved catalytic machinery is expected by descent and reported as scaffolding, never as evidence one enzyme can substitute for the other.</li>
<li><b>#2 Separate the core signal from the recognition-surface signal.</b> Every metric is computed both full-length and catalytic-core-only, and the informative quantity is the <i>contrast</i> — divergence at the tRNA/anticodon interface <i>relative to</i> the conserved core: <span class="eq">Δ = (core similarity) − (interface similarity)</span> A large positive Δ means "core conserved, recognition surface remodeled" — the interesting case.</li>
<li><b>#3 Class-blocked interpretation.</b> Class I and Class II have unrelated folds and different catalytic chemistry, so they are never aligned, ranked, clustered or superposed across classes. Cross-class structural comparisons sit at a fold-floor (TM ≈ 0.2–0.3) and are excluded from ranking by construction.</li>
<li><b>#4 Flag AlphaFold low-confidence regions.</b> Per-residue pLDDT &lt; 70 regions are masked from structural metrics and flagged where they touch a catalytic or interface residue.</li>
</ul>

<h2 id="part1">3 · Part I — Sequence similarity</h2>
<p>{extr['partI']['headline']}</p>
<p>Class-blocked multiple-sequence alignments (MAFFT E-INS-i) and strict global pairwise alignment (BLOSUM62) give, for each pair, the percent identity of the catalytic core, the anticodon-binding region, and the appended domains separately. Because the pairs are homologs, all catalytic cores are recognisably conserved ({summ['seq_cat_pid_median']}% median identity, range {summ['seq_cat_pid_range'][0]}–{summ['seq_cat_pid_range'][1]}%). The interpretable signal is the <b>relative divergence</b> Δ = catalytic %ID − anticodon %ID.</p>
{img('aars_sequence_identity_heatmap.png','sequence identity heatmap','<b>Figure 1.</b> Pairwise sequence identity within each class (Class I left, Class II right). Cognate cytosolic/mitochondrial pairs (white outlines) form bright off-diagonal blocks against a darker paralog background; cross-class cells are never computed. The RARS1/RARS2 primary pair is at the top-left of the Class I panel (32% full-length identity).')}
<p><b>RARS1/RARS2:</b> {extr['partI']['rars_result']} In other words, the RARS recognition region has diverged from its mitochondrial counterpart by a typical, unremarkable amount — it is neither conspicuously conserved nor conspicuously remodeled at the sequence level. On its own, Part I neither supports nor excludes compensation; it sets up the structural and functional tests.</p>

<h2 id="part2">4 · Part II — Structural similarity (TM-align)</h2>
<p>{extr['partII']['headline']}</p>
<p>All 37 AlphaFold models were compared by TM-align (via <code>tmtools</code>), pLDDT-gated, with a symmetric TM-score reported as the mean of the two chain-length normalisations. Three all-vs-all runs — full-length, catalytic-core-only (primary), and anticodon-domain-only — were each computed class-blocked. Every same-specificity pair is unambiguously the same fold (catalytic TM ≥ 0.5 throughout; Class&nbsp;I median {summ['struct_cat_TM_median']}). The cross-class fold-floor behaved as required (median TM ≈ 0.26, all &lt; 0.5), confirming that class-blocking is not optional but structurally mandated.</p>
<div style="display:flex;gap:16px;flex-wrap:wrap">
<div style="flex:1 1 380px">{img('aars_tmscore_heatmap.png','catalytic TM heatmap','<b>Figure 2.</b> Catalytic-domain TM-score, class-blocked. Cross-class quadrants are greyed (fold-floor, never ranked on this scale). RARS1/RARS2 (red labels, top-left) form a bright cognate block.','100%')}</div>
<div style="flex:1 1 380px">{img('aars_structural_dendrogram.png','structural dendrogram','<b>Figure 3.</b> Heuristic average-linkage clustering (distance = 1 − symmetric TM), one dendrogram per class. Presented as a similarity summary, not a phylogeny.','100%')}</div>
</div>
<p><b>RARS1/RARS2:</b> {extr['partII']['rars_result']}</p>
{img('aars_superposition_RARS.png','RARS superposition','<b>Figure 4.</b> Catalytic-domain superposition of RARS1 (cytosolic, blue) and RARS2 (mitochondrial, red), pLDDT-gated Cα traces. TM = 0.85, RMSD = 2.2&nbsp;Å. The core superimposes closely; divergence is confined to peripheral loops and termini. As the caption states, high core TM is expected by descent (these are homologs) — scaffolding, not evidence of compensation.','70%')}
<p>Structurally, then, RARS1 not only retains the arginine-charging fold but shows relatively little backbone remodeling even at its anticodon-binding domain — placing it among the <i>more</i> conserved pairs, not the divergent ones.</p>

<h2 id="part3a">5 · Part III(a) — Catalytic active-site conservation</h2>
<p>{extr['partIIIa']['headline']}</p>
<p>Class-specific catalytic residues — the Class I HIGH tetrapeptide and KMSKS loop, the Class II motif-2 arginine and acidic residues — were located in each enzyme through the family MSAs and read out cyto-vs-mito, both as residue identity and as the rigid three-dimensional "constellation" RMSD after catalytic-domain superposition. The mobile KMSKS loop is read by identity rather than apo-state RMSD (its position is not meaningful without bound substrate). Each pair's conservation is judged against a <b>within-class, different-specificity reference band</b> — the level of conservation expected simply from shared class ancestry.</p>
{img('catalytic_conservation.png','catalytic conservation lollipop','<b>Figure 5.</b> Catalytic-residue constellation RMSD per cognate pair (lollipops), with %-identical labels, against the within-class different-specificity control band (shaded). Every cognate pair sits at or below the band — the expected-by-descent conservation level. RARS1/RARS2 (red) is at the conservation floor (1.0&nbsp;Å, 100% identical).')}
<p><b>RARS1/RARS2:</b> {extr['partIIIa']['rars_result']} A marginal-confidence flag applies to the RARS2 HIGH histidine (pLDDT 67), noted but not altering the identity call. The active-site chemistry is, for practical purposes, indistinguishable between the two enzymes.</p>
<div class="callout"><p style="margin:6px 0"><b>Reading this correctly (guardrail #1):</b> 100% active-site identity is the single most "compensation-friendly-looking" number in the report — and it is precisely the number that must <i>not</i> be read as compensation evidence. It is what every homologous pair shows; conserved chemistry is a necessary precondition for cross-charging, never a demonstration of it. The barrier to compensation, if there is one, lives at tRNA recognition and in the functional data — Parts III(b) and IV.</p></div>
{img('rars_active_site.png','RARS active site closeup','<b>Figure 6.</b> RARS1 vs RARS2 catalytic residues (HIGH dyad, KMSKS) superposed — the conserved arginine-activation machinery.','62%')}

<h2 id="part3b">6 · Part III(b) — tRNA-binding interface comparison</h2>
<p>{extr['partIIIb']['headline']}</p>
<div class="callout warn"><p style="margin:6px 0"><b>Governing limitation.</b> The AlphaFold models are <b>apo monomers</b> — no tRNA is bound. The tRNA-contact surface is therefore <i>inferred</i> by transferring tRNA coordinates from experimental aaRS·tRNA co-crystals (for arginine, yeast ArgRS·tRNA<sup>Arg</sup>, PDB 1F7V) onto the superposed human catalytic domain. This is a qualitative/semi-quantitative comparison of recognition surfaces, <b>not a docking or affinity calculation</b>. Furthermore, the co-crystals carry <i>canonical</i> tRNAs, whereas mitochondrial tRNAs are structurally non-canonical (truncated or missing arms) — so the mitochondrial enzyme's true interface may be remodeled in ways this transfer cannot see. Both caveats bound every statement below.</p></div>
<p>With that framing: the catalytic core is more conserved than the tRNA-binding interface in <b>every</b> analyzable pair (Δ = core_TM − interface_TM &gt; 0 in all cases; family median {summ['iface_delta_median']}). This is the expected-by-descent scaffolding signature — the shared machinery is the conserved part, and what divergence exists is concentrated at the recognition surface. Three axes were compared per pair: contact-residue identity, interface-restricted structural similarity, and electrostatic-surface similarity (PDB2PQR→APBS, Hodgkin index vs a random-surface-patch null — tRNA is a polyanion, so the electrostatic character of the binding face is functionally central).</p>
{img('interface_overview.png','interface overview','<b>Figure 7.</b> (a) Catalytic core (blue) is more conserved than the tRNA interface (orange) in every pair. (b) Core−interface Δ ranked; family median 0.33; RARS1/RARS2 (red) below median. (c) Interface electrostatic similarity vs a random-patch null — most pairs, including RARS1, are not distinguished from generic surface (below the 90th-percentile "genuinely conserved face" line).')}
<p><b>RARS1/RARS2:</b> {extr['partIIIb']['rars_result']} Its electrostatic interface similarity (SI = 0.21) sits at only the 33rd percentile of random surface patches — i.e. the two arginine enzymes' tRNA faces are <i>not</i> especially electrostatically alike, but neither is their divergence concentrated or dramatic. In plain terms: there is <b>no evident purely-structural barrier</b> to RARS1 engaging an arginine tRNA face, but "no visible barrier in an apo, canonical-template model" is a weak, permissive statement — it raises no obstacle to the hypothesis rather than supporting it.</p>
{img('rars_interface.png','RARS interface detail','<b>Figure 8.</b> RARS1/RARS2 tRNA-binding interface: (a,b) transferred contact residues by tRNA region; (c) arginine identity elements (A20, C35, discriminator) read by both enzymes; (d,e) per-residue electrostatic potential (both faces net basic); (f) summary metrics. Qualitative apo-monomer inference from template 1F7V.')}

<h2 id="part4">7 · Part IV — Compensation: localization &amp; the DepMap buffering test</h2>
<p>This is the part that tests compensation <i>directly</i>, rather than inferring capability from similarity. It has two components.</p>

<h3>7.1 · Localization — is the cytosolic enzyme available where it would be needed?</h3>
<p>For compensation to operate, the cytosolic enzyme's product (or the enzyme itself) would have to reach the mitochondrial matrix, or the mitochondrial job would have to be doable in the cytosol. We predicted the subcellular localization of all 18 cytosolic query enzymes. (The primary prediction tools DeepLoc-2.0 / TargetP-2.0 were not installable in this environment; a documented, reproducible N-terminal mitochondrial-targeting-sequence heuristic — hydrophobic moment + net charge + arginine enrichment + acidic depletion, calibrated on 17 mitochondrial presequences — was used as the locked fallback, positive-control AUC 0.99.)</p>
{img('cyto_localization_mts.png','localization prediction','<b>Figure 9.</b> N-terminal mitochondrial-targeting-sequence propensity for the cytosolic enzymes (queries) against the 17 mitochondrial enzymes (positive control). All 18 cytosolic aaRS score cytosolic; RARS1 is among the lowest mito-probability (0.12).','78%')}
<p><b>RARS1 is predicted firmly cytosolic</b> (mito-probability 0.12; its N-terminus is the electrostatic mirror-image of a targeting presequence). No cytosolic aaRS carries a cryptic N-terminal import signal. So any RARS1→RARS2 compensation would require either a minor non-canonical import pool or a cytosolic route to the mitochondrial requirement — neither evidenced here.</p>

<h3>7.2 · DepMap buffering test — does RARS1 abundance track reduced RARS2 dependency?</h3>
<p>The direct test: across a panel of cell lines, if cytosolic RARS1 buffers the loss of RARS2, then lines with <i>higher</i> RARS1 expression should be <i>less</i> dependent on RARS2 (a CRISPR gene-effect closer to zero). Operationally this is a <b>positive</b> Spearman correlation between RARS2 gene-effect (Chronos, DepMap 24Q4) and RARS1 expression. We verified this sign logic on the four anchor lines and tested three panels: pan-cancer, myeloid-lineage, and strict-AML.</p>
{P4}
<p style="margin-top:4px" class="small muted">Statistic: Spearman ρ (nonparametric); 95% CI by BCa bootstrap (B = 10,000); permutation null (B = 10,000) as cross-check; Benjamini-Hochberg FDR within each panel across the 17 pairs. RARS1/RARS2 pre-registered as the primary pair.</p>
{img('rars_buffering_scatter.png','RARS buffering scatter','<b>Figure 10.</b> RARS1 expression vs RARS2 dependency across three panels. Anchors coloured: sensitive (NB4, U937, red) sit at more-negative RARS2 effect; resistant (THP1, KU812, blue) at less-negative. The four anchors do sit in the buffering-consistent arrangement, but the broader myeloid/AML clouds carry no correlation.')}
<p><b>Result:</b> {extr['partIV']['rars_result']}</p>
<p>Placed in family context, RARS1/RARS2 has the <b>highest</b> myeloid buffering ρ of all {summ['rars_myeloid_rho_rank'].split(' of ')[1]} pairs (rank {summ['rars_myeloid_rho_rank']}) — it is the best buffering candidate in the entire aaRS family — and it is <i>still</i> not significant. <b>No pair reaches FDR significance in the myeloid or AML panels.</b></p>
{img('buffering_overview.png','buffering overview','<b>Figure 11.</b> (a) Buffering ρ for every pair across the three panels (FDR-significant cells starred; only small negative pan-cancer effects survive FDR, none in the buffering direction that matters). (b) Myeloid-panel ρ with BCa confidence intervals; RARS1/RARS2 (red, top) has the largest point estimate but a CI spanning zero. This within-DepMap myeloid-vs-AML contrast replaces the unavailable Sanger cross-dataset replicate (see limitations).')}

<h2 id="synthesis">8 · Integrated synthesis — is RARS1→RARS2 compensation plausible?</h2>
<p>Reading the four Parts through the guardrails, the evidence lines up cleanly and points the same way:</p>
<ul class="tight">
<li><b>Capability (Parts I–III):</b> RARS1 retains everything needed to charge tRNA<sup>Arg</sup> — a same-fold catalytic domain (TM 0.85), a 100%-identical active site, and a tRNA-recognition surface that is actually <i>more</i> conserved than most pairs'. Under guardrail #1 this is <b>scaffolding, the expected homolog baseline</b> — it says compensation is not ruled out on capability grounds, nothing more.</li>
<li><b>Divergence location (guardrail #2):</b> what little divergence exists is at the recognition surface, but for RARS specifically it is modest (Δ core−interface = 0.21, 4th-lowest of 16). RARS is not a pair where the recognition surface has been conspicuously remodeled away from its partner — the sequence and structure signals are unremarkable, family-median at most.</li>
<li><b>Availability (Part IV-A):</b> RARS1 is firmly cytosolic with no import signal — there is no evidenced route for the cytosolic enzyme to reach the mitochondrial matrix.</li>
<li><b>Function (Part IV-B), the decisive test:</b> the DepMap panel shows <b>no buffering</b> of RARS2 dependency by RARS1 expression in the biologically relevant myeloid/AML lines. The only positive signal is a confounded pan-cancer artifact. RARS1/RARS2 is the family's best candidate and is still null.</li>
</ul>
<div class="callout verdict">
<h4>Bottom line</h4>
<p style="margin:6px 0">The molecular similarity between RARS1 and RARS2 is real, high, and — because they are homologs — entirely expected. It establishes that cytosolic RARS1 <i>retains the machinery</i> to perform arginine-tRNA charging, but it is scaffolding, not evidence of compensation. The one analysis that tests compensation directly, the DepMap buffering test, is <b>negative</b> in myeloid and AML lines. <b>These data therefore do not support the hypothesis that cytosolic RARS1 buffers loss of mitochondrial RARS2</b> in the AML context that motivated the study. Two honest caveats bound this conclusion: (i) a population-level null does not exclude line-specific or conditional compensation (the four anchor lines do sit in the buffering-consistent arrangement, though n = 4 is descriptive only); and (ii) had the correlation been positive, it would have been correlational, not causal. The direct functional question — does forcing RARS1 up rescue RARS2 loss? — is a wet-lab experiment, out of scope here.</p>
</div>

<h2 id="methods">9 · Methods, assumptions register &amp; limitations</h2>
<p>Full per-Part methods are in the locked method specification (<code>aars_METHOD_SPECIFICATION.md</code>) and the machine-readable parameter file (<code>aars_method_params.json</code>); the research memos behind each Part's method choices are preserved as artifacts. Key locked choices and every stated statistical assumption:</p>
<h4>Data sources</h4>
<ul class="tight">
<li><b>Sequences / annotation:</b> UniProt (reviewed, human), InterPro/Pfam domain architecture, GRCh38, HGNC-approved symbols.</li>
<li><b>Structures:</b> AlphaFold DB v6 monomer models + per-residue pLDDT confidence.</li>
<li><b>Dependency:</b> DepMap Public 24Q4 CRISPR gene-effect (<b>Chronos</b>). The gene-effect matrix is the exact 24Q4 release; the expression matrix available was a <b>later</b> DepMap release than 24Q4 — a documented mismatch, mitigated by joining on ModelID (per-line expression is release-stable) and disclosed here.</li>
<li><b>tRNA-complex templates:</b> experimental aaRS·tRNA co-crystals from the PDB (arginine: 1F7V); nearest-class templates used and flagged where no cognate co-crystal exists (AsnRS, ProRS, AlaRS).</li>
</ul>
<h4>Statistical assumptions (stated, not defaulted)</h4>
<ul class="tight">
<li><b>Correlation:</b> Spearman ρ (primary; no bivariate-normality assumed — Chronos is heavy-tailed, TPM right-skewed). Pearson r and biweight midcorrelation reported as cross-checks.</li>
<li><b>Inference:</b> two-sided Spearman p; permutation null shuffling expression labels, B = 10,000, as a nonparametric cross-check.</li>
<li><b>Effect size:</b> BCa bootstrap 95% CI on ρ (B = 10,000; bias-correction + acceleration).</li>
<li><b>Multiple testing:</b> Benjamini-Hochberg FDR within each panel across the 17 pairs; RARS1/RARS2 pre-registered as primary.</li>
<li><b>Confounder control:</b> partial Spearman controlling per-line global mitochondrial dependency (mean effect of the other 16 mito-aaRS) and RARS2's own expression.</li>
<li><b>Structure:</b> symmetric TM = mean of the two chain-normalised TM-scores; pLDDT ≥ 70 gating; clustering is heuristic average-linkage (explicitly not a phylogeny); no proteome-random homology-detection test on the catalytic core (guardrail #1).</li>
<li><b>No Bayesian priors</b> were used; frequentist throughout, per the locked specification.</li>
</ul>
<h4>Limitations</h4>
<ul class="tight">
<li><b>The interface analysis is qualitative.</b> AlphaFold models are apo monomers; the tRNA-contact surface is transferred from co-crystals, not observed, and co-crystals carry canonical (not mitochondrial) tRNAs. No docking or affinity claim is made.</li>
<li><b>Small myeloid/AML panels.</b> Myeloid n = 39, strict-AML n = 27; the buffering nulls are consistent with either a true absence of buffering or limited power, and are reported descriptively without over-interpretation.</li>
<li><b>Sanger Project Score replicate unavailable at the needed release.</b> The reachable 2018/2019 Project Score freeze contains only 2 AML lines, none of the four anchor lines, and no cytosolic aaRS, so it cannot serve as the cross-dataset buffering replicate the project convention intends. It was replaced by a within-DepMap myeloid-vs-AML robustness contrast, and used only for a qualitative n = 2 RARS2-essentiality concordance note. The newer integrated Project Score (Pacini 2021) requires a data host that was not accessible in this run.</li>
<li><b>Localization by heuristic.</b> DeepLoc-2.0 / TargetP-2.0 were not installable; the validated N-terminal MTS heuristic under-detects internal/non-cleavable import signals (documented).</li>
</ul>
"""
print("BODY assembled, chars:", len(BODY))

# ---- Artifact index (audit trail) ----
idx = json.load(open("handoff/full_artifact_index.json"))
GROUP_LABELS = {
 "foundation":"Foundation (roster, domains, sequences, AlphaFold manifest)",
 "method":"Locked method specification &amp; parameters (moderator)",
 "memos_research":"Phase-2 research memos (method audit trail)",
 "partI":"Part I — Sequence similarity",
 "partII":"Part II — Structural similarity",
 "partIIIa":"Part III(a) — Catalytic active-site conservation",
 "partIIIb":"Part III(b) — tRNA-binding interface",
 "partIV":"Part IV — Compensation (localization + DepMap buffering)",
 "depmap_inputs":"DepMap / Sanger inputs &amp; provenance",
}
ai_rows=[]
for grp, label in GROUP_LABELS.items():
    files = idx.get(grp,{})
    names = ", ".join(f"<code>{html.escape(n)}</code>" for n,v in files.items() if v)
    ai_rows.append(f'<tr><td><b>{label}</b></td><td>{len([v for v in files.values() if v])}</td><td class="small">{names}</td></tr>')
AI_TABLE = ('<table class="data"><thead><tr><th>Group</th><th>#</th><th>Files</th></tr></thead><tbody>'
            + "".join(ai_rows) + '</tbody></table>')
ARTIFACTS = f"""
<h2 id="artifacts">10 · Artifact index (audit trail)</h2>
<p>All {sum(len([v for v in g.values() if v]) for g in idx.values())} artifacts are saved to the project and grouped below. The master results table (<code>aars_master_results.csv</code>) joins all four Parts per pair; the locked method specification and the four Phase-2 research memos preserve the full method-provenance audit trail. Figures in this report are embedded (base64) so the file is fully self-contained and portable.</p>
{AI_TABLE}
<p class="small muted">Primary deliverables: this report · <code>aars_master_results.csv</code> · <code>aars_master_roster.csv</code> · the percent-identity and TM-score matrices · the catalytic-conservation and interface-comparison tables · the DepMap buffering-correlation table.</p>
"""

HTML = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Cytosolic vs mitochondrial aaRS — similarity analysis</title>
<style>{CSS}</style></head>
<body>
{BODY}
{ARTIFACTS}
<div class="foot">
<p>Computational structural-genomics analysis of the 37 human aminoacyl-tRNA synthetases. Dry-lab / in-silico only. Similarity metrics are read strictly as scaffolding (homology by descent), never as evidence of functional compensation; the DepMap buffering test is the direct functional readout and is negative for RARS1/RARS2 in myeloid/AML lines. Generated {DATE}.</p>
<p><b>Not clinical guidance.</b> This is a research analysis of cell-line dependency data; it does not describe patient outcomes and is not a basis for any clinical or therapeutic decision.</p>
</div>
</body></html>"""

with open("aars_similarity_report.html","w") as f:
    f.write(HTML)
print("WROTE aars_similarity_report.html  |  bytes:", len(HTML.encode()), "| MB:", round(len(HTML.encode())/1e6,2))


