"""Generate compact, deterministic test fixtures under `tests/testdata/` for `-profile test` and `-profile test_sc`."""
from __future__ import annotations

from pathlib import Path
import shutil
import sys
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from build_dummy_inspection_reports import (
    GENES_MOUSE,
    _simulate_asymmetric_event_reads,
    _write_synthetic_indexed_bam,
)


def build_compact_testdata(out_root: Path) -> None:
    if out_root.exists():
        shutil.rmtree(out_root)
    ref_dir = out_root / "refs"
    ref_dir.mkdir(parents=True, exist_ok=True)

    rng = np.random.default_rng(20261203)
    genes_sub = GENES_MOUSE[:30]
    n_events = 60
    seq_len = 390_000
    bases = np.array(list("ACGT"))
    genome = rng.choice(bases, size=seq_len, p=[0.27, 0.23, 0.23, 0.27])

    def _put(pos: int, dna: str) -> None:
        arr = np.array(list(dna.upper()))
        genome[pos : pos + len(arr)] = arr

    gtf_lines: list[str] = []
    event_catalog: list[dict] = []
    et_cycle = ["SE", "SE", "SE", "A3SS", "A5SS", "MXE", "RI"]

    for ev_idx in range(n_events):
        gid, gsym = genes_sub[ev_idx % len(genes_sub)]
        et = et_cycle[ev_idx % len(et_cycle)]
        base_pos = 3000 + ev_idx * 6100

        cds1_len = 420 if (ev_idx % 3 == 2) else 180
        e1_s, e1_e = base_pos, base_pos + 60 + cds1_len
        cds1_s = e1_s + 60
        up_es, up_ee = e1_s, e1_e

        is_poison_nmd = (ev_idx % 5 == 1) and (et == "SE")
        alt_len = 92 if is_poison_nmd else 96
        e2_s, e2_e = base_pos + 1200, base_pos + 1200 + alt_len
        e2b_s, e2b_e = base_pos + 1850, base_pos + 1850 + 96
        e3_s, e3_e = base_pos + 2600, base_pos + 2600 + 240
        e4_s, e4_e = base_pos + 3500, base_pos + 3500 + 220

        sense_unit = "GCTGGAAGCAAGCTG" * 60
        _put(cds1_s, "ATG" + sense_unit[: cds1_len - 3])
        if is_poison_nmd:
            _put(e2_s, sense_unit[:30] + "TAAGCTGGA" + sense_unit[: alt_len - 39])
        else:
            _put(e2_s, sense_unit[:alt_len])
        _put(e2b_s, sense_unit[:96])
        _put(e3_s, sense_unit[:207] + "TAA" + "ACGT" * 7 + "AA")

        _put(e1_e, "GTAAGT"); _put(e2_s - 2, "AG"); _put(e2_e, "GTAAGT"); _put(e3_s - 2, "AG")
        if ev_idx < 24:
            for off in (36, 44, 52, 60, 68, 76, 92):
                _put(e2_e + off, "TGCATG")
            reg_group = "rbfox_pos"
        elif ev_idx < 44:
            for off in (40, 50, 60, 70, 80):
                _put(e2_s - off, "CTCTCTCT")
            reg_group = "ptbp_neg"
        else:
            reg_group = "bg"

        tx_inc = f"ENSMUST{ev_idx:07d}1"
        tx_skp = f"ENSMUST{ev_idx:07d}2"
        attr_g = f'gene_id "{gid}"; gene_name "{gsym}"; gene_biotype "protein_coding";'
        gtf_lines.append(f"chr1\tKatana\tgene\t{e1_s+1}\t{e4_e}\t.\t+\t.\t{attr_g}")

        attr_t1 = f'{attr_g} transcript_id "{tx_inc}"; transcript_biotype "protein_coding";'
        gtf_lines.append(f"chr1\tKatana\ttranscript\t{e1_s+1}\t{e4_e}\t.\t+\t.\t{attr_t1}")
        for ex_num, (ex_s, ex_e) in enumerate(((e1_s, e1_e), (e2_s, e2_e), (e3_s, e3_e), (e4_s, e4_e)), start=1):
            gtf_lines.append(f'chr1\tKatana\texon\t{ex_s+1}\t{ex_e}\t.\t+\t.\t{attr_t1} exon_number "{ex_num}";')
        gtf_lines.append(f"chr1\tKatana\tCDS\t{cds1_s+1}\t{e1_e}\t.\t+\t0\t{attr_t1}")
        if is_poison_nmd:
            gtf_lines.append(f"chr1\tKatana\tCDS\t{e2_s+1}\t{e2_s+30}\t.\t+\t0\t{attr_t1}")
        else:
            gtf_lines.append(f"chr1\tKatana\tCDS\t{e2_s+1}\t{e2_e}\t.\t+\t0\t{attr_t1}")
            gtf_lines.append(f"chr1\tKatana\tCDS\t{e3_s+1}\t{e3_s+207}\t.\t+\t0\t{attr_t1}")

        attr_t2 = f'{attr_g} transcript_id "{tx_skp}"; transcript_biotype "protein_coding";'
        gtf_lines.append(f"chr1\tKatana\ttranscript\t{e1_s+1}\t{e4_e}\t.\t+\t.\t{attr_t2}")
        for ex_num, (ex_s, ex_e) in enumerate(((e1_s, e1_e), (e3_s, e3_e), (e4_s, e4_e)), start=1):
            gtf_lines.append(f'chr1\tKatana\texon\t{ex_s+1}\t{ex_e}\t.\t+\t.\t{attr_t2} exon_number "{ex_num}";')
        gtf_lines.append(f"chr1\tKatana\tCDS\t{cds1_s+1}\t{e1_e}\t.\t+\t0\t{attr_t2}")
        gtf_lines.append(f"chr1\tKatana\tCDS\t{e3_s+1}\t{e3_s+207}\t.\t+\t0\t{attr_t2}")

        rec = {
            "idx": ev_idx, "gene_id": gid, "gene_symbol": gsym, "event_type": et, "chr": "chr1", "strand": "+",
            "reg_group": reg_group, "tx_inc": tx_inc, "tx_skp": tx_skp,
            "exonStart_0base": e2_s, "exonEnd": e2_e, "upstreamES": up_es, "upstreamEE": up_ee, "downstreamES": e3_s, "downstreamEE": e3_e,
            "longExonStart_0base": e2_s - 36 if et == "A3SS" else e2_s,
            "longExonEnd": e2_e + 36 if et == "A5SS" else e2_e,
            "shortES": e2_s, "shortEE": e2_e,
            "flankingES": up_es if et == "A3SS" else e3_s,
            "flankingEE": up_ee if et == "A3SS" else e3_e,
            "1stExonStart_0base": e2_s, "1stExonEnd": e2_e, "2ndExonStart_0base": e2b_s, "2ndExonEnd": e2b_e,
            "riExonStart_0base": up_es, "riExonEnd": e3_e,
        }
        event_catalog.append(rec)

    fasta_p = ref_dir / "genome.fasta"
    line_bases = 80
    seq_str = "".join(genome.tolist())
    with fasta_p.open("wb") as fh:
        header = b">chr1\n"
        fh.write(header)
        offset = len(header)
        for i in range(0, seq_len, line_bases):
            fh.write(seq_str[i : i + line_bases].encode("ascii") + b"\n")
    (ref_dir / "genome.fasta.fai").write_bytes(f"chr1\t{seq_len}\t{offset}\t{line_bases}\t{line_bases + 1}\n".encode("ascii"))
    gtf_p = ref_dir / "annotation.gtf"
    gtf_p.write_bytes(("\n".join(gtf_lines) + "\n").encode("utf-8"))

    # 1. Build compact 9-sample (3 arms x 3 reps), 2-contrast Bulk katana_bundle
    bundle = out_root / "bulk_test" / "katana_bundle"
    for sub in ("pipeline_info", "refs", "qc/strandedness", "qc/multiqc", "provenance/bam_audit", "DEG", "dtu/results/stager", "dexseq_exon", "bam"):
        (bundle / sub).mkdir(parents=True, exist_ok=True)
    shutil.copy2(fasta_p, bundle / "refs/genome.fasta")
    shutil.copy2(ref_dir / "genome.fasta.fai", bundle / "refs/genome.fasta.fai")
    shutil.copy2(gtf_p, bundle / "refs/annotation.gtf")

    arms = ["WT_Basal", "WT_Depol", "Rbfox1KO_Basal"]
    samples_rows = [
        {"sample": f"{arm}_rep{rep}", "condition": arm, "subject": f"{arm}_m{rep}", "strandedness": "reverse", "read_length": 150}
        for arm in arms for rep in (1, 2, 3)
    ]
    pd.DataFrame(samples_rows).to_csv(bundle / "pipeline_info/samplesheet.valid.csv", index=False, lineterminator="\n")

    contrasts = [
        ("Rbfox1KO_Basal_vs_WT_Basal", "Rbfox1KO_Basal", "WT_Basal"),
        ("WT_Depol_vs_WT_Basal", "WT_Depol", "WT_Basal"),
    ]
    pd.DataFrame([{"contrast": c, "treatment": t, "control": d, "paired": False, "design": "~ condition"} for c, t, d in contrasts]).to_csv(
        bundle / "pipeline_info/contrastsheet.valid.csv", index=False, lineterminator="\n"
    )
    pd.DataFrame([{"gene_id": g, "gene_name": s} for g, s in genes_sub]).to_csv(bundle / "refs/annotation.tsv", sep="\t", index=False, lineterminator="\n")

    strand_rows = []
    for r in samples_rows:
        sid = r["sample"]
        anti = round(float(rng.uniform(0.96, 0.985)), 4)
        strand_rows.append({"sample": sid, "forward_fraction": round(1.0 - anti, 4), "reverse_fraction": anti, "resolved_strandedness": "reverse"})
        pd.DataFrame([{"sample": sid, "primary_mapped_reads": int(rng.integers(38_000_000, 52_000_000))}]).to_csv(
            bundle / f"provenance/bam_audit/{sid}.primary_metrics.tsv", sep="\t", index=False, lineterminator="\n"
        )
    pd.DataFrame(strand_rows).to_csv(bundle / "qc/strandedness/strandedness.summary.tsv", sep="\t", index=False, lineterminator="\n")

    bins = np.linspace(0, 99, 100)
    mqc_lines = ["Sample\t" + "\t".join(str(int(b)) for b in bins)]
    for r in samples_rows:
        curve = (0.58 + 0.62 * np.sin(np.pi * np.clip(bins / 99.0, 0, 1) ** 0.72)) * rng.uniform(0.97, 1.03, size=len(bins))
        curve[-1] = 0.07
        curve = curve / curve.mean()
        mqc_lines.append(r["sample"] + "\t" + "\t".join(f"{v:.4f}" for v in curve))
    (bundle / "qc/multiqc/mqc_qualimap_gene_coverage_profile_1.txt").write_bytes(("\n".join(mqc_lines) + "\n").encode("utf-8"))
    (bundle / "qc/multiqc/multiqc_report.html").write_bytes(b"<!doctype html><html><body><h1>MultiQC Summary</h1></body></html>\n")

    sids_all = [r["sample"] for r in samples_rows]
    psi_true = np.zeros((len(event_catalog), len(sids_all)), dtype=float)
    for i, ev in enumerate(event_catalog):
        base_p = 0.68 if ev["reg_group"] == "rbfox_pos" else (0.28 if ev["reg_group"] == "ptbp_neg" else float(rng.uniform(0.30, 0.70)))
        for j, r in enumerate(samples_rows):
            arm = r["condition"]
            shift = (-0.35 if "Rbfox1KO" in arm else 0.0) + (0.15 if "Depol" in arm else 0.0) if ev["reg_group"] == "rbfox_pos" else (
                (0.32 if "Depol" in arm else 0.0) if ev["reg_group"] == "ptbp_neg" else 0.0
            )
            psi_true[i, j] = np.clip(base_p + shift + rng.normal(0.0, 0.03), 0.04, 0.96)

    norm_rows = []
    for idx_g, (gid, gsym) in enumerate(genes_sub):
        rec_n: dict[str, object] = {"gene_id": gid, "gene_symbol": gsym}
        for r in samples_rows:
            arm = r["condition"]
            mu = 45.0 if (gsym == "Rbfox1" and "Rbfox1KO" in arm) else (1500.0 if (gsym in {"Fos", "Arc", "Bdnf", "Homer1"} and "Depol" in arm) else 460.0)
            rec_n[r["sample"]] = round(float(mu * rng.uniform(0.88, 1.12)), 2)
        norm_rows.append(rec_n)
    norm_df = pd.DataFrame(norm_rows)
    norm_df.to_csv(bundle / "DEG/all.normalised_counts.tsv", sep="\t", index=False, lineterminator="\n")

    locus_biases = [(1.0, 1.1, 1.6, 1.6, 1.6, 1.6) for _ in event_catalog]
    for j, r in enumerate(samples_rows):
        sample_reads = []
        for i, ev in enumerate(event_catalog):
            sample_reads.extend(_simulate_asymmetric_event_reads(ev, float(psi_true[i, j]), junc_depth=28.0, exon_bias=locus_biases[i], rng=rng))
        _write_synthetic_indexed_bam(bundle / "bam" / f"{r['sample']}.bam", seq_len, sample_reads, reported_mapped_reads=7_500_000)

    ijc_mat = np.zeros((len(event_catalog), len(sids_all)), dtype=int)
    sjc_mat = np.zeros((len(event_catalog), len(sids_all)), dtype=int)
    inc_lvl_mat = np.zeros((len(event_catalog), len(sids_all)), dtype=float)
    for i, ev in enumerate(event_catalog):
        for j in range(len(sids_all)):
            tot_d = int(rng.integers(5, 9)) if (ev["reg_group"] == "bg" and i % 3 == 0) else int(rng.integers(38, 85))
            c_inc = max(0, min(tot_d, int(round(float(psi_true[i, j]) * tot_d))))
            c_skp = max(0, tot_d - c_inc)
            ijc_mat[i, j] = c_inc
            sjc_mat[i, j] = c_skp
            ni = c_inc / 190.0
            ns = c_skp / 99.0
            inc_lvl_mat[i, j] = round(ni / (ni + ns), 3) if (ni + ns) > 0 else round(float(psi_true[i, j]), 3)

    for cid, num_arm, den_arm in contrasts:
        num_idx = [j for j, r in enumerate(samples_rows) if r["condition"] == num_arm]
        den_idx = [j for j, r in enumerate(samples_rows) if r["condition"] == den_arm]
        r_post = bundle / "rmats" / cid / "rmats_post"
        r_post.mkdir(parents=True, exist_ok=True)
        sup_dir = bundle / "suppa" / cid / "diffsplice/per_local_event"
        sup_dir.mkdir(parents=True, exist_ok=True)

        by_et: dict[str, list[dict]] = {et: [] for et in ("SE", "A3SS", "A5SS", "MXE", "RI")}
        suppa_rows, dtu_rows, dex_rows = [], [], []
        for i, ev in enumerate(event_catalog):
            et = ev["event_type"]
            p1, p2 = inc_lvl_mat[i, num_idx], inc_lvl_mat[i, den_idx]
            ijc1 = ijc_mat[i, num_idx].tolist()
            sjc1 = sjc_mat[i, num_idx].tolist()
            ijc2 = ijc_mat[i, den_idx].tolist()
            sjc2 = sjc_mat[i, den_idx].tolist()
            dpsi = float(p1.mean() - p2.mean())
            pv = float(stats.ttest_ind(p1, p2, equal_var=False).pvalue)
            if not np.isfinite(pv):
                pv = 1.0
            if abs(dpsi) >= 0.20:
                pv = min(pv, 10 ** (-float(rng.uniform(4.2, 8.5))))

            base_row: dict[str, object] = {"ID": i, "GeneID": f'"{ev["gene_id"]}"', "geneSymbol": f'"{ev["gene_symbol"]}"', "chr": "chr1", "strand": "+"}
            if et == "SE":
                base_row.update({k: ev[k] for k in ("exonStart_0base", "exonEnd", "upstreamES", "upstreamEE", "downstreamES", "downstreamEE")})
            elif et in ("A3SS", "A5SS"):
                base_row.update({k: ev[k] for k in ("longExonStart_0base", "longExonEnd", "shortES", "shortEE", "flankingES", "flankingEE")})
            elif et == "MXE":
                base_row.update({k: ev[k] for k in ("1stExonStart_0base", "1stExonEnd", "2ndExonStart_0base", "2ndExonEnd", "upstreamES", "upstreamEE", "downstreamES", "downstreamEE")})
            else:
                base_row.update({k: ev[k] for k in ("riExonStart_0base", "riExonEnd", "upstreamES", "upstreamEE", "downstreamES", "downstreamEE")})
            base_row.update({
                "ID.1": i,
                "IJC_SAMPLE_1": ",".join(map(str, ijc1)),
                "SJC_SAMPLE_1": ",".join(map(str, sjc1)),
                "IJC_SAMPLE_2": ",".join(map(str, ijc2)),
                "SJC_SAMPLE_2": ",".join(map(str, sjc2)),
                "IncFormLen": 190,
                "SkipFormLen": 99,
                "PValue": pv,
                "FDR": min(1.0, pv * 5.0),
                "IncLevel1": ",".join(f"{x:.3f}" for x in p1),
                "IncLevel2": ",".join(f"{x:.3f}" for x in p2),
                "IncLevelDifference": round(dpsi, 4),
            })
            by_et[et].append(base_row)
            suppa_rows.append({"event_id": f"{ev['gene_id']};{et}:chr1:{ev['exonStart_0base']}-{ev['exonEnd']}:+", f"{cid}_dPSI": round(dpsi * 0.92, 4), f"{cid}_p-val": min(1.0, pv * 2.0)})
            dex_rows.append({"groupID": ev["gene_id"], "featureID": f"E{i:03d}", "pvalue": pv, "padj": min(1.0, pv * 4.0), "log2fold": round(dpsi * 2.8, 4)})
            dtu_rows.append({"geneID": ev["gene_id"], "txID": ev["tx_inc"], "gene": min(1.0, pv * 3.5), "transcript": min(1.0, pv * 4.0)})

        for et, r_list in by_et.items():
            df_et = pd.DataFrame(r_list)
            df_et.to_csv(r_post / f"{et}.MATS.JCEC.txt", sep="\t", index=False, lineterminator="\n")
            df_et.to_csv(r_post / f"{et}.MATS.JC.txt", sep="\t", index=False, lineterminator="\n")
        pd.DataFrame(suppa_rows).to_csv(sup_dir / "local_events.dpsi", sep="\t", index=False, lineterminator="\n")
        pd.DataFrame(dtu_rows).to_csv(bundle / f"dtu/results/stager/getAdjustedPValues.{cid}.tsv", sep="\t", index=False, lineterminator="\n")
        pd.DataFrame(dex_rows).to_csv(bundle / f"dexseq_exon/DEXSeqResults.{cid}.csv", index=False, lineterminator="\n")

        deg_rows = []
        num_s = [r["sample"] for r in samples_rows if r["condition"] == num_arm]
        den_s = [r["sample"] for r in samples_rows if r["condition"] == den_arm]
        for _, nr in norm_df.iterrows():
            v1 = np.array([float(nr[s]) for s in num_s])
            v2 = np.array([float(nr[s]) for s in den_s])
            lfc = float(np.log2((v1.mean() + 1.0) / (v2.mean() + 1.0)))
            pv_g = float(stats.ttest_ind(np.log2(v1 + 1.0), np.log2(v2 + 1.0)).pvalue)
            if abs(lfc) > 0.7:
                pv_g = min(pv_g, 1e-5)
            deg_rows.append({"gene_id": nr["gene_id"], "gene_symbol": nr["gene_symbol"], "baseMean": round(float((v1.mean() + v2.mean()) / 2), 2), "log2FoldChange": round(lfc, 4), "pvalue": pv_g, "padj": min(1.0, pv_g * 3.5)})
        pd.DataFrame(deg_rows).to_csv(bundle / f"DEG/{cid}.deseq2.results.tsv", sep="\t", index=False, lineterminator="\n")

    # 2. Build compact 96-cell, 6-donor, 2-subtype Single-Cell test dataset
    sc_in = out_root / "sc_test"
    sc_in.mkdir(parents=True, exist_ok=True)
    donors = [("Donor1", "Depol_Stim"), ("Donor2", "Depol_Stim"), ("Donor3", "Depol_Stim"),
              ("Donor4", "Basal_Ctrl"), ("Donor5", "Basal_Ctrl"), ("Donor6", "Basal_Ctrl")]
    cell_types = ["Excitatory_L23", "Parvalbumin_GABA"]
    cell_rows = [
        {"cell_id": f"{d_id}_{ct[:3]}_{k+1:02d}", "donor_id": d_id, "condition": cond, "cell_type": ct, "qc_pass": True}
        for d_id, cond in donors for ct in cell_types for k in range(8)
    ]
    cells_df = pd.DataFrame(cell_rows)
    cells_df.to_csv(sc_in / "sc_cells.tsv", sep="\t", index=False, lineterminator="\n")

    ev_rows, eg_rows = [], []
    for ev in event_catalog:
        et = ev["event_type"]
        eid = f"{et}:chr1:+:{ev['exonStart_0base']}:{ev['exonEnd']}:{ev['upstreamES']}:{ev['upstreamEE']}:{ev['downstreamES']}:{ev['downstreamEE']}"
        ev_rows.append({
            "event_id": eid, "gene_id": ev["gene_id"], "gene_symbol": ev["gene_symbol"], "event_type": et,
            "chr": "chr1", "strand": "+", "comparison_id": "Depol_Stim_vs_Basal_Ctrl",
            "exonStart_0base": ev["exonStart_0base"], "exonEnd": ev["exonEnd"],
            "upstreamES": ev["upstreamES"], "upstreamEE": ev["upstreamEE"],
            "downstreamES": ev["downstreamES"], "downstreamEE": ev["downstreamEE"],
            "longExonStart_0base": ev["longExonStart_0base"], "longExonEnd": ev["longExonEnd"],
            "shortES": ev["shortES"], "shortEE": ev["shortEE"],
            "flankingES": ev["flankingES"], "flankingEE": ev["flankingEE"],
            "1stExonStart_0base": ev["1stExonStart_0base"], "1stExonEnd": ev["1stExonEnd"],
            "2ndExonStart_0base": ev["2ndExonStart_0base"], "2ndExonEnd": ev["2ndExonEnd"],
            "riExonStart_0base": ev["riExonStart_0base"], "riExonEnd": ev["riExonEnd"],
        })
        eg_rows.append({"event_id": eid, "gene_id": ev["gene_id"], "gene_symbol": ev["gene_symbol"]})

    ev_ids = [r["event_id"] for r in ev_rows]
    c_ids = cells_df["cell_id"].tolist()
    psi_mat = np.full((len(c_ids), len(ev_ids)), np.nan, dtype=float)
    sup_mat = np.zeros((len(c_ids), len(ev_ids)), dtype=float)
    for j, ev in enumerate(event_catalog):
        for i, cr in enumerate(cell_rows):
            if rng.random() < 0.12:
                continue
            sup = float(rng.integers(6, 28))
            p_mu = 0.30 if ev["reg_group"] == "rbfox_pos" else (0.68 if ev["reg_group"] == "ptbp_neg" else 0.50)
            if ev["reg_group"] == "rbfox_pos" and cr["condition"] == "Depol_Stim":
                p_mu += 0.38
            elif ev["reg_group"] == "ptbp_neg" and cr["condition"] == "Depol_Stim":
                p_mu -= 0.32
            if cr["cell_type"] == "Parvalbumin_GABA" and j % 3 == 0:
                p_mu = np.clip(p_mu + 0.16, 0.05, 0.95)
            inc = rng.binomial(int(sup), np.clip(p_mu + rng.normal(0.0, 0.04), 0.02, 0.98))
            psi_mat[i, j] = round(inc / sup, 4)
            sup_mat[i, j] = sup

    stim_m = cells_df["condition"].eq("Depol_Stim").to_numpy()
    ctrl_m = cells_df["condition"].eq("Basal_Ctrl").to_numpy()
    for j, r_e in enumerate(ev_rows):
        v1 = psi_mat[stim_m, j]; v1 = v1[np.isfinite(v1)]
        v2 = psi_mat[ctrl_m, j]; v2 = v2[np.isfinite(v2)]
        r_e["dpsi"] = round(float(v1.mean() - v2.mean()), 4) if len(v1) and len(v2) else 0.0
        pv = float(stats.ttest_ind(v1, v2, equal_var=False).pvalue) if len(v1) >= 3 and len(v2) >= 3 else 1.0
        r_e["pvalue"] = pv if np.isfinite(pv) else 1.0
        r_e["fdr"] = min(1.0, r_e["pvalue"] * 3.5)

    pd.DataFrame(ev_rows).to_csv(sc_in / "sc_events.tsv", sep="\t", index=False, lineterminator="\n")
    pd.DataFrame(eg_rows).to_csv(sc_in / "sc_event_genes.tsv", sep="\t", index=False, lineterminator="\n")
    pd.DataFrame(psi_mat, index=c_ids, columns=ev_ids).to_csv(sc_in / "sc_psi.tsv.gz", sep="\t", index_label="cell_id", compression="gzip", lineterminator="\n")
    pd.DataFrame(sup_mat, index=c_ids, columns=ev_ids).to_csv(sc_in / "sc_support.tsv.gz", sep="\t", index_label="cell_id", compression="gzip", lineterminator="\n")

    g_syms = [s for _, s in genes_sub]
    expr_mat = np.zeros((len(c_ids), len(g_syms)), dtype=float)
    for i, cr in enumerate(cell_rows):
        for g_i, gsym in enumerate(g_syms):
            lam = 26.0 if (gsym in {"Fos", "Arc", "Bdnf", "Homer1"} and cr["condition"] == "Depol_Stim") else (
                22.0 if (gsym in {"Grin1", "Camk2a", "Dlg4"} and cr["cell_type"] == "Excitatory_L23") else 4.0
            )
            expr_mat[i, g_i] = round(float(np.log2(rng.poisson(lam) + 1.0)), 4)
    pd.DataFrame(expr_mat, index=c_ids, columns=g_syms).to_csv(sc_in / "sc_expression.tsv.gz", sep="\t", index_label="cell_id", compression="gzip", lineterminator="\n")

    tot_bytes = sum(f.stat().st_size for f in out_root.rglob("*") if f.is_file())
    print(f"Generated compact testdata in {out_root}: {tot_bytes / (1024 * 1024):.2f} MB")


if __name__ == "__main__":
    build_compact_testdata(ROOT / "tests" / "testdata")
