import gzip
import sys
from contextlib import nullcontext
from . import vcf


def main(args):
    pop1 = vcf.get_samples_from_file(args.pop1)
    pop2 = vcf.get_samples_from_file(args.pop2)
    pop1_idx = vcf.extract_sample_index(args.vcf, pop1)
    pop2_idx = vcf.extract_sample_index(args.vcf, pop2)

    if args.site is not None:
        hdr = ["CHROM", "POS", "DAF", "POP1_ALT", "POP1_REF", "POP2_ALT", "POP2_REF"]
    elif args.site2 is not None:
        hdr = ["CHROM", "POS", "DAF"]

    handler = gzip.open if args.vcf.lower().endswith(".gz") else open
    if args.out is not None:
        outfile = args.out + ".site.daf"
    with (
        handler(args.vcf, "rt") as fin,
        open(outfile, "w") if args.out else nullcontext(sys.stdout) as fout
    ):
        fout.write("\t".join(hdr)+"\n")
        tmp_chrom = ""
        for line in fin:
            if line.startswith("#"):
                continue
            else:
                fields = line.rstrip("\n").split("\t")
                chrom, pos = fields[0], fields[1]
                if chrom != tmp_chrom:
                    tmp_chrom = chrom
                    print(f"\tAnalyzing {tmp_chrom}", file=sys.stderr)
                else:
                    pop1_alt_ac, pop1_ref_ac = vcf.get_allele_count(fields, pop1_idx)
                    pop2_alt_ac, pop2_ref_ac = vcf.get_allele_count(fields, pop2_idx)
                    if (pop1_alt_ac + pop1_ref_ac != 0) and (pop2_alt_ac + pop2_ref_ac != 0):
                        pop1_daf = pop1_alt_ac / (pop1_alt_ac + pop1_ref_ac)
                        pop2_daf = pop2_alt_ac / (pop2_alt_ac + pop2_ref_ac)
                        delta_allele_freqency = abs(pop1_daf - pop2_daf)
                        if args.site is not None and delta_allele_freqency >= args.site:
                            fout.write("\t".join([chrom, pos, f"{delta_allele_freqency:.3f}", str(pop1_alt_ac), str(pop1_ref_ac), str(pop2_alt_ac), str(pop2_ref_ac)])+"\n")
                        if args.site2 is not None and delta_allele_freqency >= args.site2:
                            fout.write("\t".join([chrom, pos, f"{delta_allele_freqency:.3f}"])+"\n")
                        else:
                            continue


if __name__ == "__main__":
    main()
