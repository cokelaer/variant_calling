import os
import re
import shutil
import tempfile
import subprocess
from sequana_pipelines.variant_calling.main import main
from click.testing import CliRunner

import pytest
import yaml

from . import test_dir

sharedir = f"{test_dir}/data"
reference = sharedir+ os.sep + "JB409847.fasta"
annotation = sharedir + os.sep + "JB409847.gbk"


def test_standalone_subprocess():
    directory = tempfile.TemporaryDirectory()
    cmd = "sequana_variant_calling --input-directory {} "
    cmd += "--working-directory {}  --force --annotation-file {} "
    cmd += " --reference-file {}"
    cmd = cmd.format(sharedir, directory.name, annotation, reference)
    subprocess.call(cmd.split())



def test_standalone_script():

    wk = tempfile.TemporaryDirectory()
    runner = CliRunner()
    results = runner.invoke(main,
        ["--input-directory", sharedir, "--working-directory", wk.name, "--force", 
            "--annotation-file", annotation,
            "--reference-file", reference])
    assert results.exit_code == 0

def test_standalone_script_with_coverage():

    wk = tempfile.TemporaryDirectory()
    runner = CliRunner()
    results = runner.invoke(main,
        ["--input-directory", sharedir, "--working-directory", wk.name, "--force", 
            "--annotation-file", annotation, "--do-coverage",
            "--reference-file", reference])
    assert results.exit_code == 0




def test_check_output_ref_annot():

    with tempfile.TemporaryDirectory() as wk:

        cmd = "sequana_variant_calling --input-directory {} "
        cmd += "--working-directory {}  --force --annotation-file {} "
        cmd += " --reference-file {}"
        cmd = cmd.format(sharedir, wk, annotation, reference)
        # create the wokring directory and script
        subprocess.call(cmd.split())

        subprocess.call("bash variant_calling.sh".split(), cwd=wk)

        from sequana.variants import VariantFile

        vcf = VariantFile(wk + "/data/freebayes/data.raw.vcf")
        vv = [vcf._variant_to_dict(v) for v in vcf]
        # this may change depending on the freebayes version...
        assert len(vv) == pytest.approx(65, 2)
        vv = vv[0].copy()
        del vv['freebayes_score']
        del vv['fisher_pvalue']

        del vv['depth']
        del vv['frequency']
        del vv['strand_balance']
        del vv['ID']
        print(vv)
        assert vv == {'alternative': 'T',
             'chr': 'JB409847',
             #'depth': 24,
             'type': 'snp',
             #'frequency': '0.250',
             'position': 2221,
             'reference': 'C',
             #'strand_balance': '0.333'
            }


def test_version():
    cmd = "sequana_variant_calling --version"
    subprocess.call(cmd.split())

def test_check_output_no_annotation():

    with tempfile.TemporaryDirectory() as wk:

        cmd = "sequana_variant_calling --input-directory {} "
        cmd += "--working-directory {}  --force "
        cmd += " --reference-file {}"
        cmd = cmd.format(sharedir, wk, reference)
        # create the wokring directory and script
        subprocess.call(cmd.split())

        subprocess.call("bash variant_calling.sh".split(), cwd=wk)

        from sequana.variants import VariantFile
        vcf = VariantFile(wk + "/data/freebayes/data.raw.vcf")
        
        vv = [vcf._variant_to_dict(v) for v in vcf]
        # this may change depending on the freebayes version...
        assert len(vv) == pytest.approx(65, .1)
        vv = vv[0].copy()
        del vv['freebayes_score']
        del vv['fisher_pvalue']
        del vv['depth']
        del vv['frequency']
        del vv['strand_balance']
        del vv['ID']
        print(vv)
        assert vv == {'alternative': 'T',
             'chr': 'JB409847',
             #'depth': 24,   " sometimes 24 or 23
             #'freebayes_score': 2.78452e-14,
             'type': 'snp',
             #'frequency': '0.250',   # freebayes 1.3.9 gives 0.250 previous version were giving 0.261...
             'position': 2221,
             'reference': 'C',
             #'strand_balance': '0.333'
            }


def test_version():
    cmd = "sequana_variant_calling --version"
    subprocess.call(cmd.split())


def test_single_end_fastp():
    # single-end data with fastp used to fail on the missing R2 output
    with tempfile.TemporaryDirectory() as wk:
        cmd = f"sequana_variant_calling --input-directory {sharedir} --input-pattern data_R1_.fastq.gz "
        cmd += f"--working-directory {wk} --force --reference-file {reference}"
        subprocess.call(cmd.split())
        subprocess.call("bash variant_calling.sh".split(), cwd=wk)

        assert os.path.exists(wk + "/data/fastp/data_R1_.fastq.gz")
        assert os.path.exists(wk + "/outputs/stats.csv")


@pytest.mark.parametrize("option", ["--nanopore", "--pacbio"])
def test_long_reads_disable_fastp(option):
    with tempfile.TemporaryDirectory() as wk:
        runner = CliRunner()
        results = runner.invoke(
            main,
            ["--input-directory", sharedir, "--input-pattern", "data_R1_.fastq.gz", "--working-directory", wk,
             "--force", "--reference-file", reference, option],
        )
        assert results.exit_code == 0

        with open(wk + "/config.yaml") as fin:
            assert yaml.safe_load(fin)["fastp"]["do"] is False

        subprocess.call("bash variant_calling.sh".split(), cwd=wk)
        assert os.path.exists(wk + "/outputs/stats.csv")


def run_pipeline(wk, args, reference=reference):
    """Set up a working directory in wk, run the pipeline and check that it completed"""
    results = CliRunner().invoke(main, ["--working-directory", wk, "--force", "--reference-file", reference] + args)
    assert results.exit_code == 0
    assert subprocess.call(["bash", "variant_calling.sh"], cwd=wk) == 0


def test_joint_calling():
    with tempfile.TemporaryDirectory() as indir, tempfile.TemporaryDirectory() as wk:
        for sample in ["A", "B"]:
            for tag in ["_R1_", "_R2_"]:
                shutil.copy(f"{sharedir}/data{tag}.fastq.gz", f"{indir}/{sample}{tag}.fastq.gz")

        run_pipeline(wk, ["--input-directory", indir, "--do-joint-calling", "--annotation-file", annotation])
        assert os.path.exists(wk + "/joint_calling/variant_calling.html")


@pytest.mark.parametrize("contig", ["plasmid", "tig_at"])
def test_contig_name(contig):
    # these names used to be truncated when collecting the freebayes chunks
    with tempfile.TemporaryDirectory() as indir, tempfile.TemporaryDirectory() as wk:
        renamed = f"{indir}/renamed.fasta"
        with open(reference) as fin, open(renamed, "w") as fout:
            fout.write(fin.read().replace(">JB409847", f">{contig}", 1))

        run_pipeline(wk, ["--input-directory", sharedir], reference=renamed)


@pytest.mark.parametrize(
    "args", [[], ["--input-pattern", "data_R1_.fastq.gz"]], ids=["paired", "single"]
)
def test_bwa_split(args):
    with tempfile.TemporaryDirectory() as wk:
        run_pipeline(wk, ["--input-directory", sharedir, "--aligner-choice", "bwa_split"] + args)


def test_bam_input():
    with tempfile.TemporaryDirectory() as first, tempfile.TemporaryDirectory() as wk:
        run_pipeline(first, ["--input-directory", sharedir])

        run_pipeline(wk, ["--input-directory", first + "/data/bwa", "--input-pattern", "*.bam"])
        assert os.path.exists(wk + "/data/fastqc/fastqc.done")


def setup_with_config(wk, args, changes, reference=reference):
    """Set up a working directory in wk and override some values of its config file"""
    args = ["--working-directory", wk, "--force", "--reference-file", reference, "--input-directory", sharedir] + args
    assert CliRunner().invoke(main, args).exit_code == 0

    with open(wk + "/config.yaml") as fin:
        config = yaml.safe_load(fin)
    for section, values in changes.items():
        config[section].update(values)
    with open(wk + "/config.yaml", "w") as fout:
        yaml.safe_dump(config, fout)


def test_bwa_config_is_used():
    with tempfile.TemporaryDirectory() as indir, tempfile.TemporaryDirectory() as wk:
        # a reference without index, so that bwa_index is part of the jobs
        new_reference = shutil.copy(reference, indir)
        changes = {"bwa": {"threads": 3}, "bwa_index": {"threads": 2, "options": "-b 1000"}}
        setup_with_config(wk, [], changes, reference=new_reference)

        cmd = ["snakemake", "-s", "variant_calling.rules", "--configfile", "config.yaml", "-n", "-p", "-c", "4"]
        output = subprocess.check_output(cmd + ["data/bwa/data.sorted.bam"], cwd=wk, text=True)
        assert "bwa mem -t 3 " in output
        assert "bwa index -a is -b 1000 " in output
        index_job = output.split("rule bwa_index:")[1].split("bwa index")[0]
        assert "threads: 2" in index_job


def test_bwa_split_config_is_used():
    with tempfile.TemporaryDirectory() as wk:
        setup_with_config(wk, ["--aligner-choice", "bwa_split"], {"bwa_split": {"threads": 3, "options": "-T 31 -M"}})
        assert subprocess.call(["bash", "variant_calling.sh"], cwd=wk) == 0

        with open(wk + "/data/split/data.part_001.log") as fin:
            assert "bwa mem -t 3 -T 31 -M " in fin.read()


@pytest.mark.parametrize("option", ["--nanopore", "--pacbio"])
def test_long_reads_and_aligner_choice(option):
    with tempfile.TemporaryDirectory() as wk:
        args = ["--input-directory", sharedir, "--working-directory", wk, "--force", "--reference-file", reference]

        results = CliRunner().invoke(main, args + [option, "--aligner-choice", "bwa"])
        assert results.exit_code != 0
        assert "cannot be used with" in results.output

        assert CliRunner().invoke(main, args + [option, "--aligner-choice", "minimap2"]).exit_code == 0


# https://github.com/sequana/variant_calling/issues/29
@pytest.mark.parametrize(
    "off", [[], ["fastp", "fastqc", "sambamba_markdup"]], ids=["defaults", "nothing_to_report"]
)
def test_multiqc_without_coverage_and_snpeff(off):
    with tempfile.TemporaryDirectory() as wk:
        setup_with_config(wk, [], {section: {"do": False} for section in off})
        assert subprocess.call(["bash", "variant_calling.sh"], cwd=wk) == 0

        assert os.path.exists(wk + "/multiqc/multiqc_report.html") is not bool(off)
        assert os.path.exists(wk + "/data/freebayes_vcf_filter/data.filter.bcf")
        assert os.path.exists(wk + "/summary.html")


def write_gff(genbank, output):
    """Write a minimal GFF3 file with the CDS found in the test GenBank file"""
    with open(genbank) as fin, open(output, "w") as fout:
        fout.write("##gff-version 3\n##sequence-region JB409847 1 19795\n")
        for i, match in enumerate(re.finditer(r"^ {5}CDS +(complement\()?<?(\d+)\.\.>?(\d+)", fin.read(), re.M)):
            strand = "-" if match[1] else "+"
            location = f"{match[2]}\t{match[3]}\t.\t{strand}"
            fout.write(f"JB409847\ttest\tgene\t{location}\t.\tID=gene{i}\n")
            fout.write(f"JB409847\ttest\tCDS\t{location}\t0\tID=cds{i};Parent=gene{i}\n")


# https://github.com/sequana/variant_calling/issues/28
@pytest.mark.parametrize("extension", ["gbk", "gff"])
def test_reference_and_annotation_names_differ(extension):
    with tempfile.TemporaryDirectory() as indir, tempfile.TemporaryDirectory() as wk:
        genome = shutil.copy(reference, f"{indir}/genome_v1.fasta")
        other = f"{indir}/other_name.{extension}"
        if extension == "gbk":
            shutil.copy(annotation, other)
        else:
            write_gff(annotation, other)

        run_pipeline(wk, ["--input-directory", sharedir, "--annotation-file", other], reference=genome)

        with open(wk + "/data/snpeff/data.ann.vcf") as fin:
            assert "missense_variant" in fin.read()
