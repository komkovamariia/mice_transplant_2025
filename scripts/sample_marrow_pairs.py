"""Uniformly sample complete read pairs from a tab-delimited SRA spot stream."""
import argparse
import gzip
from pathlib import Path
import random
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run")
    parser.add_argument("spots", type=int)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    selected = set(random.Random(1031).sample(range(1, args.spots + 1), 250_000))
    args.directory.mkdir(parents=True, exist_ok=True)
    prefix = args.directory / args.run
    index = 0
    with gzip.open(f"{prefix}_1.fq.gz", "wb", compresslevel=1) as first, gzip.open(
        f"{prefix}_2.fq.gz", "wb", compresslevel=1
    ) as second:
        for index, row in enumerate(sys.stdin.buffer, 1):
            if index not in selected:
                continue
            sequence, lengths, quality = row.rstrip(b"\n").split(b"\t")
            left, right = map(int, lengths.split(b","))
            if min(left, right) <= 0 or len(sequence) != len(quality) or len(sequence) != left + right:
                raise ValueError(f"{args.run}, spot {index}: inconsistent mate lengths")
            header = f"@{args.run}.{index}\n".encode()
            for stream, start, end in [(first, 0, left), (second, left, left + right)]:
                stream.write(header + sequence[start:end] + b"\n+\n" + quality[start:end] + b"\n")
            selected.remove(index)
    if selected or index != args.spots:
        raise ValueError(f"{args.run}: incomplete source archive")


if __name__ == "__main__":
    main()
