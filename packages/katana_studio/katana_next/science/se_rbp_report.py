"""Readable, reload-verified SE motif evidence, RNA maps and sequence logos."""
from __future__ import annotations

import hashlib
import html
import json
import re
import shutil
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np
import pandas as pd

from katana_next._net_core.motif_scanner import IndexedFasta, load_motif_database
from katana_next.science.se_rbp import sequence_from_blocks


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(8*1024*1024), b""):
            h.update(block)
    return h.hexdigest()


def verify_sites(directory):
    directory = Path(directory)
    frozen = json.loads((directory/"ANALYSIS_FREEZE.json").read_text(encoding="utf-8"))
    fasta_path = frozen.get("genome_fasta") or next(x["path"] for x in frozen["input_files"] if x["path"].endswith(".fa"))
    fasta = IndexedFasta(Path(fasta_path))
    sites = pd.read_parquet(directory/"sites.parquet")
    windows = pd.read_parquet(directory/"sequences.parquet").set_index("window_id")
    unique = sites.drop_duplicates(["scan_token", "window_id", "start_1based", "stop_1based"])
    cache = {}
    with fasta.fasta.open("rb") as stream:
        for row in unique.itertuples(index=False):
            w = windows.loc[row.window_id]
            a, b = int(row.start_1based)-1, int(row.stop_1based)
            if row.matched_rna_sequence != w.sequence[a:b].replace("T", "U"):
                raise ValueError("Matched sequence differs from original scanned string")
            key = (row.chr, row.strand, row.hit_genomic_blocks_json)
            if key not in cache:
                cache[key] = sequence_from_blocks(fasta, stream, row.chr, row.strand,
                                                 json.loads(row.hit_genomic_blocks_json)).replace("T", "U")
            if cache[key] != row.matched_rna_sequence:
                raise ValueError("Actual FASTA block sequence round-trip mismatch")
            if "junction" in row.region and not a < row.junction_offset < b:
                raise ValueError("Noncrossing site incorrectly marked as splice-junction motif")
            if len(row.matched_rna_sequence) != row.width or row.site_pvalue > frozen["policy"]["site_pvalue"]:
                raise ValueError("FIMO width/threshold mismatch")
    result = {"all_unique_sites_checked": len(unique), "genome_substrings_reloaded": len(cache),
              "negative_strand_sites_checked": int(unique.strand.eq("-").sum()),
              "junction_sites_checked": int(unique.region.str.contains("junction").sum()),
              "exact_sequence_and_block_round_trip": True,
              "original_input_hashes_unchanged": all(digest(x["path"]) == x["sha256"] for x in frozen["input_files"])}
    if not result["original_input_hashes_unchanged"]:
        raise ValueError("Original input changed")
    (directory/"SEQUENCE_VALIDATION.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    return result


def _logo(pwm, title, path):
    import matplotlib.pyplot as plt
    from matplotlib.font_manager import FontProperties
    from matplotlib.patches import PathPatch
    from matplotlib.textpath import TextPath
    from matplotlib.transforms import Affine2D
    pwm = np.asarray(pwm, float)
    pwm = pwm/pwm.sum(axis=1, keepdims=True)
    entropy = -(pwm*np.log2(np.maximum(pwm, 1e-300))).sum(axis=1)
    heights = pwm*(2-entropy)[:, None]
    colors = dict(A="#228833", C="#4477AA", G="#CCBB44", U="#CC6677")
    fig, ax = plt.subplots(figsize=(max(4, len(pwm)*.38), 2.4))
    for i, column in enumerate(heights):
        bottom = 0
        for j in np.argsort(column):
            height, base = column[j], "ACGU"[j]
            if height < 1e-7:
                continue
            text = TextPath((0, 0), base, size=1, prop=FontProperties(family="DejaVu Sans", weight="bold"))
            bounds = text.get_extents()
            transform = Affine2D().translate(-bounds.x0, -bounds.y0).scale(.86/bounds.width, height/bounds.height).translate(i+.07, bottom)
            ax.add_patch(PathPatch(text, transform=transform+ax.transData, color=colors[base], lw=0))
            bottom += height
    ax.set(xlim=(0, len(pwm)), ylim=(0, 2.05), ylabel="Information (bits)", xlabel="Motif position")
    ax.set_xticks(np.arange(len(pwm))+.5, np.arange(1, len(pwm)+1))
    ax.set_title(title, fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    fig.savefig(path.with_suffix(".svg"))
    plt.close(fig)


def _map(sites, windows, pairs, rbp, evidence, output):
    import matplotlib.pyplot as plt
    own = sites[sites.RBP.str.casefold().eq(rbp.casefold()) & sites.evidence_class.eq(evidence)]
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.2), sharey=True)
    curves = []
    for ax, region, edges in zip(axes, ["upstream_intron", "cassette_exon", "downstream_intron"],
                                [np.arange(-200, -19, 20), np.linspace(0, 100, 11), np.linspace(6, 200, 11)], strict=True):
        valid = set(windows.loc[windows.region.eq(region), "event_id"])
        for direction, color in [("inclusion_up", "#0072B2"), ("inclusion_down", "#D55E00")]:
            paired = pairs[pairs.status.eq("matched") & pairs.direction.eq(direction)]
            for role, column, style in [("foreground", "foreground_event", "-"), ("background", "background_event", "--")]:
                ids = set(paired[column]) & valid
                hits = own[own.region.eq(region) & own.event_id.isin(ids)]
                values = []
                for a, b in zip(edges[:-1], edges[1:]):
                    h = hits[hits.relative_position.ge(a) & hits.relative_position.lt(b)]
                    fraction = h.event_id.nunique()/len(ids) if ids else np.nan
                    values.append(fraction)
                    curves.append({"RBP": rbp, "evidence_class": evidence, "region": region, "direction": direction,
                                   "role": role, "bin_start": a, "bin_end": b, "event_denominator": len(ids), "fraction_with_site": fraction})
                ax.plot((edges[:-1]+edges[1:])/2, values, style, color=color,
                        label=f"{direction.replace('inclusion_', '')} {role} (n={len(ids)})", lw=1.6)
        ax.set_title(region.replace("_", " "), fontsize=10)
        ax.set_xlabel("Cassette length (%)" if region == "cassette_exon" else "RNA-oriented distance from cassette boundary (nt)", fontsize=8)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(alpha=.15)
    axes[0].set_ylabel("Fraction of matched gene events with site")
    axes[-1].legend(fontsize=7, loc="upper left", bbox_to_anchor=(1.01, 1))
    fig.suptitle(f"{rbp} | {evidence} | descriptive positional map, not per-bin significance", fontsize=10)
    fig.tight_layout()
    fig.savefig(output, dpi=160, bbox_inches="tight")
    fig.savefig(output.with_suffix(".svg"), bbox_inches="tight")
    plt.close(fig)
    return curves


def build_report(directory):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    directory = Path(directory)
    (directory/"figures").mkdir(exist_ok=True)
    (directory/"logos").mkdir(exist_ok=True)
    summary = json.loads((directory/"RESULTS.json").read_text(encoding="utf-8"))
    frozen = json.loads((directory/"ANALYSIS_FREEZE.json").read_text(encoding="utf-8"))
    enrichment = pd.read_parquet(directory/"enrichment.parquet")
    catalog = pd.read_parquet(directory/"motif_catalog.parquet")
    sites = pd.read_parquet(directory/"sites.parquet")
    windows = pd.read_parquet(directory/"sequences.parquet")
    pairs = pd.read_parquet(directory/"matching.parquet")
    fasta_text = "".join(f">{r.window_id} {r.region} {r.gene_symbol} {r.role} genomic_strand={r.genomic_strand}\n{r.sequence_rna}\n"
                         for r in windows.itertuples(index=False))
    fasta_export = directory/"all_sequences.rna.fa"
    if fasta_export.exists() and fasta_export.read_text(encoding="ascii") != fasta_text:
        old = directory/"all_sequences.original_scan_export.rna.fa"
        if not old.exists():
            shutil.copy2(fasta_export, old)
    fasta_export.write_text(fasta_text, encoding="ascii")
    # A necessary lower bound on ANY best-word P is min(background)^width.
    # This flags proven lack of screening power, without deleting hypotheses or
    # retrospectively relaxing the site threshold / BH family after seeing P.
    coverage = catalog.copy()
    coverage["site_P_hard_lower_bound_by_width"] = min(summary["fimo"]["background_ACGT"])**coverage.width
    coverage["provably_unattainable_at_fixed_site_P"] = coverage.site_P_hard_lower_bound_by_width.gt(summary["policy"]["site_pvalue"])
    coverage.to_csv(directory/"SITE_THRESHOLD_COVERAGE.tsv", sep="\t", index=False)
    impossible = int(coverage.provably_unattainable_at_fixed_site_P.sum())
    significant = enrichment[enrichment.enrichment_fdr.lt(.05)].copy()
    significant.to_csv(directory/"significant_enrichment_BH005.tsv", sep="\t", index=False)
    foreground = sites[sites.role.eq("foreground")].copy()
    # Enrichment is an RBP/evidence union test, not individual PWM significance.
    fg = foreground.merge(enrichment[["RBP", "evidence_class", "region", "direction", "enrichment_pvalue", "enrichment_fdr", "status"]],
                          on=["RBP", "evidence_class", "region", "direction"], how="left", validate="many_to_one")
    fg.to_csv(directory/"DAS_actual_motif_hits_with_enrichment.tsv", sep="\t", index=False)
    fg[fg.enrichment_fdr.lt(.05)].to_csv(directory/"significant_RBP_actual_hit_sequences.tsv", sep="\t", index=False)
    bed = []
    for i, row in enumerate(foreground.drop_duplicates(["scan_token", "window_id", "start_1based", "stop_1based"]).itertuples(index=False)):
        blocks = sorted(json.loads(row.hit_genomic_blocks_json))
        start, end = blocks[0][0], blocks[-1][1]
        bed.append([row.chr, start, end, f"site{i:07d}:{row.scan_token}:{row.window_id}", 0, row.strand, start, end, "0", len(blocks),
                    ",".join(str(b-a) for a, b in blocks)+",", ",".join(str(a-start) for a, b in blocks)+","])
    pd.DataFrame(bed).to_csv(directory/"DAS_motif_sites.split_blocks.bed", sep="\t", header=False, index=False)
    motifs = []
    for db in frozen["databases"]:
        motifs.extend(load_motif_database(Path(db["path"]), organism=frozen.get("species", "Mus_musculus")))
    by_identity = {(m.rbp, m.motif_id, m.source, m.evidence_class): m for m in motifs}
    motif_lookup = {row.motif_token: by_identity[(row.RBP, row.motif_id, row.source, row.evidence_class)]
                    for row in catalog.itertuples(index=False)}
    ranked = enrichment.sort_values(["enrichment_fdr", "enrichment_pvalue", "RBP", "region", "direction"])
    display = ranked.drop_duplicates(["RBP", "evidence_class"]).head(6)
    logo_tokens = set(t for s in significant.motif_tokens for t in s.split(";"))
    # Also illustrate a prespecified top-six descriptive view when no discovery
    # survives correction; it is never relabelled as significant enrichment.
    for row in display.itertuples(index=False):
        choices = catalog[(catalog.RBP.str.casefold() == row.RBP.casefold()) & catalog.evidence_class.eq(row.evidence_class)]
        observed = foreground[foreground.motif_token.isin(choices.motif_token)].groupby("motif_token").event_id.nunique()
        token = observed.sort_values(ascending=False).index[0] if len(observed) else choices.motif_token.iloc[0]
        logo_tokens.add(token)
    logo_manifest = []
    for token in sorted(logo_tokens):
        motif = motif_lookup[token]
        pwm = np.asarray(motif.pwm)/np.asarray(motif.pwm).sum(axis=1, keepdims=True)
        pd.DataFrame(pwm, columns=list("ACGU")).rename_axis("position_0based").to_csv(directory/"logos"/(token+".pwm.tsv"), sep="\t")
        _logo(pwm, f"{motif.rbp} | {token}\n{motif.evidence_class}", directory/"logos"/(token+".png"))
        logo_manifest.append({"motif_token": token, "RBP": motif.rbp, "motif_id": motif.motif_id,
                              "source": motif.source, "evidence_class": motif.evidence_class,
                              "consensus_not_actual_hit": "".join("ACGU"[x] for x in pwm.argmax(axis=1)), "logo": f"logos/{token}.png"})
    logos = pd.DataFrame(logo_manifest)
    logos.to_csv(directory/"logo_manifest.tsv", sep="\t", index=False)
    curves, map_files = [], []
    for i, row in enumerate(display.itertuples(index=False)):
        path = directory/"figures"/f"position_{i+1}_{re.sub('[^A-Za-z0-9]', '_', row.RBP)}.png"
        curves.extend(_map(sites, windows, pairs, row.RBP, row.evidence_class, path))
        map_files.append((row, path))
    pd.DataFrame(curves).to_csv(directory/"positional_map_source.tsv", sep="\t", index=False)
    top = ranked.head(20).iloc[::-1]
    fig, ax = plt.subplots(figsize=(11, 7))
    y = np.arange(len(top))
    colors = np.where(top.enrichment_fdr.lt(.05), "#0072B2", "#8C929A")
    ax.scatter(top.hit_fraction_difference, y, s=25+30*-np.log10(top.enrichment_pvalue.clip(lower=1e-12)), c=colors)
    labels = [f"{r.RBP} | {r.region} | {r.direction} | {r.evidence_class}" for r in top.itertuples()]
    ax.set_yticks(y, labels, fontsize=7)
    ax.axvline(0, color="black", lw=.7)
    ax.set_xlabel("Foreground minus matched-control hit fraction")
    ax.set_title("SE RBP hypotheses: top 20 ranked, blue only if global BH FDR < 0.05")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(directory/"figures/enrichment_overview.png", dpi=160)
    fig.savefig(directory/"figures/enrichment_overview.svg")
    plt.close(fig)
    validation = verify_sites(directory)
    columns = ["RBP", "evidence_class", "region", "direction", "matched_gene_pairs", "foreground_hit_genes", "background_hit_genes", "hit_fraction_difference", "enrichment_pvalue", "enrichment_fdr"]
    heading = (f"Detected {len(significant)} RBP / evidence / region / direction hypotheses passing global BH FDR < 0.05." if len(significant) else
               "No motif enrichment passed global BH FDR < 0.05 in this scan. Non-significance does not establish absence of RBP activity.")
    parts = ["<!doctype html><html lang='en'><meta charset='utf-8'><title>Katana SE RBP real evidence</title>",
        "<style>body{font:16px Georgia,serif;max-width:1280px;margin:40px auto;color:#20313c;padding:0 25px}h1,h2{color:#12576b}table{border-collapse:collapse;font:12px sans-serif;max-width:100%}td,th{padding:6px;border:1px solid #cbd4d9}img{max-width:100%}code{overflow-wrap:anywhere}a{color:#006b8c}.note{background:#f0f5f7;padding:18px}.rna{font:13px monospace;overflow-wrap:anywhere}details{padding:8px;border-bottom:1px solid #ddd}</style>",
        f"<h1>Katana: SE Sequence Impact and RBP Motifs</h1><p>{html.escape(summary['comparison'])}; {html.escape(frozen.get('species', 'Mus_musculus'))} / {html.escape(frozen['genome_build'])}; dPSI = {html.escape(frozen.get('numerator', 'numerator'))} - {html.escape(frozen.get('denominator', 'denominator'))} inclusion.</p>",
        f"<div class='note'><b>{heading}</b><p>Post-processing of existing DAS calls; no quantification rerun, DAS refit, or HPC job submission. Motif hits represent sequence predictions rather than direct occupancy or causal validation in these samples.</p></div>",
        f"<p>Retained {summary['selected_SE']} SE events across {summary['selected_genes']} genes; {sum(summary['matched_by_direction'].values())} independent matched gene pairs; directional denominators {html.escape(str(summary['matched_by_direction']))}. Scanned {summary['motif_assignments']} species-matched motif assignments across {summary['RBPs']} RBPs with separated evidence tiers ({summary['hypotheses']} total hypotheses).</p>",
        "<h2>1. Enrichment Summary</h2><p>Top 20 rows are displayed below; full denominators, P/FDR values, negative tests, and matching losses are included in the attached tables. Grey rows are non-significant. Site-level P/q and enrichment FDR test distinct hypotheses.</p>",
        f"<p><b>Detection-power boundary:</b> A fixed screening threshold of site P <= {summary['policy']['site_pvalue']:g} is conservative for short motifs; {impossible}/{len(catalog)} motif assignments cannot attain this threshold by motif width alone and are recorded as untestable rather than negative. The pre-specified {summary['hypotheses']:,}-hypothesis family is unchanged; see SITE_THRESHOLD_COVERAGE.tsv.</p>",
        ranked[columns].head(20).to_html(index=False, float_format=lambda x: f"{x:.4g}"),
        "<img src='figures/enrichment_overview.png'>",
        "<h2>2. Mature-RNA vs Flanking Intronic Sequences</h2><p>Scans cover the full included/skipped cassette exon as well as both inclusion junctions and the skipping junction (counting only hits that physically span a splice junction). Expected sequence availability shifts follow dPSI direction and do not imply DNA mutation or altered binding affinity.</p><p>Upstream and downstream flanking introns are evaluated separately in 5' to 3' RNA orientation with core splice-site 20/6-nt masks; intronic hits represent candidate cis-regulatory associations rather than sequences removed from mature mRNA.</p>",
        "<h2>3. Positional Profiles and Motif Logos</h2><p>Positional curves display descriptive binned hit proportions without per-bin significance claims (solid: foreground DAS; dashed: matched control; blue: inclusion up; orange: inclusion down). Logos depict reference database PWMs.</p>"]
    for row, path in map_files:
        parts.append(f"<h3>{html.escape(row.RBP)} / {html.escape(row.evidence_class)}: best row FDR={row.enrichment_fdr:.4g}</h3><img src='{path.relative_to(directory).as_posix()}'>")
        available = logos[(logos.RBP.str.casefold() == row.RBP.casefold()) & logos.evidence_class.eq(row.evidence_class)]
        for logo in available.head(4).itertuples():
            parts.append(f"<img style='width:420px' src='{logo.logo}'><p>{html.escape(logo.motif_id)}; {html.escape(logo.source)}</p>")
    parts.append("<h2>4. Reference Motif Hit Examples</h2><p>Pre-specified display order: enrichment FDR, DAS FDR, event ID, motif token. All foreground/background hits and non-significant hypotheses are available in the downloadable tables.</p>")
    examples = fg.sort_values(["enrichment_fdr", "DAS_fdr", "event_id", "motif_token"]).drop_duplicates(["event_id", "region"]).head(12)
    for row in examples.itertuples():
        parts.append(f"<details open><summary>{html.escape(row.gene_symbol)} | {html.escape(row.RBP)} | {row.region} | dPSI={row.dpsi:+.3f}, DAS FDR={row.DAS_fdr:.4g}</summary><p>{row.chr} ({row.strand}); RNA-ordered 0-based half-open blocks: <code>{row.hit_genomic_blocks_json}</code></p><p class='rna'>{html.escape(row.rna_context)}</p><p>{row.availability_interpretation}; site P={row.site_pvalue:.3g}, enrichment FDR={row.enrichment_fdr:.4g}; {row.evidence_class}. Shared identical-PWM RBPs: {html.escape(row.indistinguishable_PWM_RBPs)}</p></details>")
    parts.extend(["<h2>5. Motif Database Coverage and Scope</h2><p>Scans available species-matched PWMs from CISBP-RNA 2.00 and ATtRACT, preserving source provenance across RBPDB, RNAcompete, HTR-SELEX, and RBNS without counting overlapping database entries as independent biological replicates. Homology-inferred assignments remain explicitly labeled as inferred. Reference CLIP peaks and sequence motifs do not substitute for sample-specific binding or perturbation assays.</p>",
        "<h2>6. Reproducible Attachments</h2><ul>"])
    for path in ["enrichment.tsv", "significant_enrichment_BH005.tsv", "matching.tsv", "sequence_audit.tsv", "frozen_selected_DAS_SE.tsv", "DAS_actual_motif_hits_with_enrichment.tsv", "significant_RBP_actual_hit_sequences.tsv", "DAS_actual_motif_hits.rna.fa", "all_sequences.rna.fa", "DAS_motif_sites.split_blocks.bed", "logo_manifest.tsv", "motif_catalog.tsv", "positional_map_source.tsv", "ANALYSIS_FREEZE.json", "SEQUENCE_VALIDATION.json", "PUBLIC_DATABASE_COVERAGE.tsv", "AGGREGATED_SOURCE_AUDIT.tsv", "SITE_THRESHOLD_COVERAGE.tsv", "fimo/motifs.meme"]:
        parts.append(f"<li><a href='{path}'>{path}</a></li>")
    parts.extend(["</ul>", f"<p>All {validation['all_unique_sites_checked']} unique PWM loci were re-extracted from segmented genomic FASTA coordinates and verified base-by-base ({validation['negative_strand_sites_checked']} minus-strand, {validation['junction_sites_checked']} junction-spanning). All input SHA256 digests are preserved.</p>",
        "<p>Matched controls balance GC, cassette length, read depth, and baseline PSI; intron length/composition, cell state, and multi-protein complexes remain potential confounders. Confidence intervals are paired-proportion approximations; use exact P values at small denominators.</p>",
        "<h2>7. Other Splicing Event Classes</h2><p>This legacy fixed-site workflow evaluates skipped exons (SE) only; for unified 5-class (SE, A3SS, A5SS, MXE, RI) 13-channel FWL and mature-mRNA path analysis, use the primary <code>splicetrace</code> engine.</p>"])
    (directory/"REPORT.html").write_text("\n".join(parts), encoding="utf-8")
    (directory/"CONCLUSION.md").write_text(f"# {summary['comparison']} SE RBP\n\n{heading}\n\nSelected SE: {summary['selected_SE']}; matched directions: {summary['matched_by_direction']}; hypotheses: {summary['hypotheses']}.\n\nNo quantification or DAS refit. Motif association/predicted availability is not functional or causal validation.\n", encoding="utf-8")
    return {"significant_rows": len(significant), "logos": len(logos), "sequence_validation": validation}


def package_report(directory, archive=None):
    directory = Path(directory)
    archive = Path(archive) if archive else directory.parent/(directory.name+"_evidence.zip")
    files = sorted(p for p in directory.rglob("*") if p.is_file())
    manifest = [{"path": p.relative_to(directory).as_posix(), "bytes": p.stat().st_size, "sha256": digest(p)} for p in files if p.name != "EVIDENCE_MANIFEST.json"]
    (directory/"EVIDENCE_MANIFEST.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    with ZipFile(archive, "x", ZIP_DEFLATED) as z:
        for p in sorted(p for p in directory.rglob("*") if p.is_file()):
            z.write(p, p.relative_to(directory))
    with ZipFile(archive) as z:
        if z.testzip() is not None:
            raise ValueError("Evidence ZIP CRC failed")
        for item in manifest:
            if hashlib.sha256(z.read(item["path"])).hexdigest() != item["sha256"]:
                raise ValueError("Evidence ZIP member SHA failed")
    receipt = {"path": str(archive), "bytes": archive.stat().st_size, "sha256": digest(archive), "CRC_and_member_SHA_verified": True, "files": len(manifest)+1}
    archive.with_suffix(".verification.json").write_text(json.dumps(receipt, indent=2), encoding="utf-8")
    return receipt
