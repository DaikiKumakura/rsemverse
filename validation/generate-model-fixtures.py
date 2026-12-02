"""Generate the four RSEM model types from deterministic toy alignments."""

import argparse
import random
import subprocess
from pathlib import Path


def write_sam(path, transcripts, paired, scored):
    with path.open("w", encoding="ascii", newline="\n") as stream:
        print("@HD\tVN:1.6\tSO:queryname", file=stream)
        for name, sequence in transcripts.items():
            print(f"@SQ\tSN:{name}\tLN:{len(sequence)}", file=stream)
        for i in range(240):
            name = "t1" if i % 4 else "t2"
            position = 1 + (i * 13) % 300
            read_name = f"r{i:04d}"
            quality = chr(33 + 25 + i % 12) * 50 if scored else "*"
            first = transcripts[name][position - 1 : position + 49]
            if paired:
                mate = position + 90 + i % 30
                length = mate + 50 - position
                second = transcripts[name][mate - 1 : mate + 49]
                rows = [
                    [read_name, 99, name, position, 60, "50M", "=", mate, length, first, quality],
                    [read_name, 147, name, mate, 60, "50M", "=", position, -length, second, quality],
                ]
            else:
                rows = [[read_name, 0, name, position, 60, "50M", "*", 0, 0, first, quality]]
            for row in rows:
                print(*row, "NM:i:0", sep="\t", file=stream)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rsem", type=Path, help="Directory of RSEM executables")
    parser.add_argument("output", type=Path, help="New output directory")
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir()
    rsem = args.rsem.resolve()
    rng = random.Random(74)
    transcripts = {f"t{i}": "".join(rng.choices("ACGT", k=600)) for i in (1, 2)}
    fasta = output / "transcripts.fa"
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in transcripts.items()), encoding="ascii")
    subprocess.run([rsem / "rsem-prepare-reference", fasta, "ref"], cwd=output, check=True)
    for model_type in range(4):
        paired = model_type >= 2
        scored = bool(model_type % 2)
        sample = f"model{model_type}"
        sam = output / f"{sample}.sam"
        write_sam(sam, transcripts, paired, scored)
        command = [rsem / "rsem-calculate-expression", "--alignments", "--no-bam-output", "--seed", "74"]
        if paired:
            command.append("--paired-end")
        if not scored:
            command.append("--no-qualities")
        subprocess.run([*command, sam, "ref", sample], cwd=output, check=True)


if __name__ == "__main__":
    main()
