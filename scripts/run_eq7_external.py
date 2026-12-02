"""Prepare independent public libraries and import TRUST4 reports for matched panels."""
import argparse
import hashlib
import json
import re
import shutil
import subprocess
import time
from http.client import HTTPException
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlopen
import pandas as pd

STUDY = "PRJNA954716"
ZHENG = "PRJNA650133"
ASSEMBLER = "TRUST4 v1.1.7"
CHAIN = "TRB"
ENA = "https://ftp.sra.ebi.ac.uk/vol1/fastq"
PRODUCTIVE_CDR3 = r"[ACDEFGHIKLMNPQRSTVWY]+"
V_GENES = {
    "TRA": re.compile(r"(?:TRA|TRD)V\d+[DN]?(?:-\d+)?(?:[/\-]DV\d+(?:-\d+)?)?"),
    "TRB": re.compile(r"TRBV\d+(?:-\d+)?"),
}


def checksum(path, algorithm="sha256"):
    with path.open("rb") as source:
        return hashlib.file_digest(source, algorithm).hexdigest()


def fetch_read(reads, run, mate, expected):
    path = reads / f"{run}_{mate}.fastq.gz"
    if path.is_file() and checksum(path, "md5") == expected:
        return path
    url = f"{ENA}/{run[:6]}/0{run[-2:]}/{run}/{path.name}"
    pending = path.with_suffix(".tmp")
    for attempt in range(3):
        try:
            with urlopen(url, timeout=90) as response, pending.open("wb") as target:
                shutil.copyfileobj(response, target)
            if checksum(pending, "md5") != expected:
                raise ValueError(f"ENA checksum mismatch for {path.name}.")
        except (OSError, HTTPException, ValueError):
            pending.unlink(missing_ok=True)
            if attempt == 2:
                raise
            time.sleep(2 ** attempt)
        else:
            pending.replace(path)
            return path


def prepare_public(work, metadata, trust4, reference, threads, chains=(CHAIN,)):
    reads, reports = work / "reads", work / "trust4_reports"
    reads.mkdir(parents=True, exist_ok=True)
    reports.mkdir(parents=True, exist_ok=True)
    for sample in metadata.itertuples(index=False):
        run = sample.sample_id
        report_path = reports / f"{run}_report.tsv"
        fastqs = [
            fetch_read(reads, run, mate, expected)
            for mate, expected in enumerate((sample.fastq_md5_r1, sample.fastq_md5_r2), start=1)
        ]
        provenance = {
            "assembler": ASSEMBLER, "reference_sha256": checksum(reference),
            "run_trust4_sha256": checksum(trust4),
            "trust4_binary_sha256": checksum(trust4.with_name("trust4")),
            "fastq_md5": [sample.fastq_md5_r1, sample.fastq_md5_r2],
        }
        provenance_path = reports / f"{run}_assembly.json"
        existing = json.loads(provenance_path.read_text()) if provenance_path.is_file() else {}
        if report_path.is_file() and existing == {**provenance, "report_sha256": checksum(report_path)}:
            for chain in chains:
                read_trust4_report(report_path, run, chain)
            continue
        print(f"Assembling {run} with {ASSEMBLER}", flush=True)
        with TemporaryDirectory(prefix=f"{run}_", dir=reports) as temporary:
            command = [
                str(trust4), "-f", str(reference), "--ref", str(reference),
                "-1", str(fastqs[0]), "-2", str(fastqs[1]), "--repseq", "-o", run,
                "--od", temporary, "--clean", "1", "-t", str(threads),
            ]
            with (reports / f"{run}.log").open("w") as log:
                subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
            if ASSEMBLER not in (reports / f"{run}.log").read_text():
                raise ValueError(f"Expected {ASSEMBLER} in the assembly log for {run}.")
            assembly = Path(temporary) / report_path.name
            for chain in chains:
                read_trust4_report(assembly, run, chain)
            assembly.replace(report_path)
        _write_json({**provenance, "report_sha256": checksum(report_path)}, provenance_path)


def unambiguous_v(call, chain=CHAIN):
    genes = {hit.split("*", 1)[0].strip().replace("/", "-") for hit in re.split(r"[|,;]", call)}
    if len(genes) != 1:
        return ""
    gene = genes.pop()
    return gene if V_GENES[chain].fullmatch(gene) else ""


def read_trust4_report(path, run, chain=CHAIN):
    report = pd.read_csv(path, sep="\t", usecols=["#count", "CDR3aa", "V", "J"], keep_default_na=False)
    numeric = pd.to_numeric(report["#count"], errors="raise")
    if not (numeric.gt(0) & numeric.mod(1).eq(0)).all():
        raise ValueError(f"Expected positive integer read counts for {run}.")
    report["v_gene"] = report["V"].map(lambda call: unambiguous_v(call, chain))
    functional = (
        report["CDR3aa"].str.fullmatch(PRODUCTIVE_CDR3) & report["v_gene"].ne("")
        & report["J"].str.startswith(f"{chain}J")
    )
    counts = report.loc[functional].groupby(["CDR3aa", "v_gene"])["#count"].sum().astype("int64")
    if counts.empty:
        raise ValueError(f"No productive {chain} aaV with a unique V call in {run}.")
    counts.index = pd.Index(counts.index.to_list(), tupleize_cols=False)
    qc = {
        "sample_id": run, "n_trust4_rows": len(report), f"n_productive_{chain.lower()}_aav": len(counts),
        f"n_productive_{chain.lower()}_read_fragments": int(counts.sum()), "report_sha256": checksum(path),
    }
    return counts.rename(run), qc


def external_raw(work, metadata, chain=CHAIN):
    raw, audit = {}, []
    for group, rows in metadata.groupby("group_no"):
        libraries = []
        for run in rows["sample_id"]:
            path = work / "trust4_reports" / f"{run}_report.tsv"
            counts, qc = read_trust4_report(path, run, chain)
            libraries.append(counts)
            audit.append(qc)
        raw[group] = pd.concat(libraries, axis=1).fillna(0).astype("int64").sort_index()
    return raw, pd.DataFrame(audit)


def _write_json(record, path):
    pending = path.with_suffix(".json.tmp")
    pending.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    pending.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", choices=(STUDY, ZHENG), required=True)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--trust4", type=Path, required=True)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()
    tool = args.trust4.resolve()
    reference = args.reference or tool.parent / "mouse" / "mouse_IMGT+C.fa"
    root = Path(__file__).resolve().parents[1]
    metadata = pd.read_csv(root / "config" / f"{args.study.lower()}_samples.csv")
    prepare_public(args.work_dir.resolve(), metadata, tool, reference.resolve(), args.threads,
                   tuple(V_GENES) if args.study == ZHENG else (CHAIN,))


if __name__ == "__main__":
    main()
