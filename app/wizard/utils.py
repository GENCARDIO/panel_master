import os
import subprocess
import pybedtools
from collections import defaultdict


def sort_bed(bed):
    """
    Sort an input bed file by coordinates

    :param str bed: input bed file
    :return str sorted_bed: sorted bed file
    """

    tmp_bed = bed.replace(".bed", ".tmp.bed")
    o = open(tmp_bed, "w")

    chr_mito_list = []

    with open(bed) as f:
        for line in f:
            line = line.rstrip("\n")
            tmp = line.split("\t")
            if len(tmp) == 3:
                extra_field = "DUMMY"
                tmp.append(extra_field)
            if line.startswith("chrM\t") or line.startswith("M\t"):
                chr_mito_list.append("\t".join(tmp))
            else:
                o.write("\t".join(tmp) + "\n")
    f.close()
    for line in chr_mito_list:
        o.write(line+"\n")
    o.close()

    sorted_bed = tmp_bed.replace(".tmp.bed", ".sorted.bed")
    cmd = "sort -k1,1V -k2,2n -k3,3n {} | uniq | cut -f 1,2,3,4 | grep -v 'chrM' | grep -P '^(chr)?[0-9|X|Y|M]+\t' > {}".format(
        tmp_bed, sorted_bed
    )



    print(cmd)
    p1 = subprocess.run(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    output = p1.stdout.decode("UTF-8")
    error = p1.stderr.decode("UTF-8")

    return sorted_bed


def merge_bed(bed):
    """
    Merge an input bed

    :param str bed: input bed file
    :return str merged_bed: merged bed file
    """
    merged_bed = bed.replace(".bed", ".merged.bed")
    a = pybedtools.BedTool(bed)
    c = a.merge(c=4, o="distinct", d=120).saveas(merged_bed)

    return merged_bed


def bed_to_dict(bed):
    """
    Read a bed file and return a dictionary

    :param str bed: input bed file
    :return dict bed_dict: bed dictionary
    """
    bed_dict = defaultdict(dict)
    with open(bed) as f:
        for line in f:
            line = line.rstrip("\n")
            tmp = line.split("\t")
            bed_dict[line] = []
    f.close()
    return bed_dict


def parse_gff_info(sep, info_field):
    """
    Parse info field from GFF3 format

    :param str info_field: info field to be parsed
    :return dict info_dict: dictionary with field names as keys and field values as values
    """
    info_list = info_field.split(";")
    info_dict = dict()
    for field in info_list:
        tmp_field = field.split("=")
        if len(tmp_field) > 1:
            name = tmp_field[0]
            value = tmp_field[1]
            info_dict[name] = value
    return info_dict


def compress_bed(input_bed) -> None:
    """
    Compress a plain text vcf
    """
    output_bed = input_bed.replace(".bed", ".bed.gz")
    cmd = ("bgzip -c {} > {}").format(input_bed, output_bed)

    if not os.path.isfile(output_bed):
        msg = f" INFO: Compressing BED {input_bed}"

        p1 = subprocess.run(
            cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE
        )
        # output = p1.stdout.decode("UTF-8")
        error = p1.stderr.decode("UTF-8")
        if p1.returncode != 0:
            msg = f" ERROR: Could not create a gzip for BED {input_bed}"


def index_bed(input_bed: str) -> None:
    """
    Index a bgzipped bed
    """
    output_bed_tbi = f"{input_bed}.tbi"
    cmd = ("tabix -p bed {} -f").format(input_bed)
    if not os.path.isfile(output_bed_tbi):
        msg = f" INFO: Indexing vcf {input_bed}"

        p1 = subprocess.run(
            cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE
        )
        # output = p1.stdout.decode("UTF-8")
        error = p1.stderr.decode("UTF-8")
        if p1.returncode != 0:
            msg = f" ERROR: Could not create an index file for for BED {input_bed}"
