import csv
import re
import unittest
import os


def file_exists(directory, filename):
    file_path = os.path.join(directory, filename)
    return os.path.exists(file_path)


def _parse_version(version_str):
    return tuple(int(p) for p in re.findall(r'\d+', version_str))


class CommandLineTests(unittest.TestCase):

    def test_version(self):
        os.system('freyja --version')

    def test_demix(self):
        os.system('freyja demix freyja/data/test.tsv freyja/data/test.depth \
                   --output test.demixed.tsv')
        self.assertTrue(file_exists('.', "test.demixed.tsv"))

        with open('test.demixed.tsv') as f:
            reader = csv.reader(f, delimiter='\t')
            result = {row[0]: row[1] for row in reader if len(row) >= 2}

        self.assertEqual(result['pathogen'], 'SARS-CoV-2')
        self.assertGreater(float(result['coverage']), 90.0)

        lineages = result['lineages'].split()
        self.assertIn('A', lineages)
        self.assertIn('AY.48', lineages)

        abundances = [float(a) for a in result['abundances'].split()]
        self.assertAlmostEqual(sum(abundances), 1.0, places=2)

    def test_pathogen_label_custom_barcodes(self):
        import click
        from click.testing import CliRunner
        from freyja.utils import get_pathogen_label

        @click.command()
        @click.option('--pathogen', default='SARS-CoV-2')
        @click.option('--barcodes', default='')
        def cmd(pathogen, barcodes):
            click.echo(get_pathogen_label(barcodes, pathogen))

        def run(*args):
            return CliRunner().invoke(cmd, list(args)).output.strip()

        self.assertEqual(run(), 'SARS-CoV-2')
        self.assertEqual(run('--barcodes', 'x'), 'n/a')
        self.assertEqual(run('--barcodes', 'x', '--pathogen', 'SARS-CoV-2'),
                         'SARS-CoV-2')
        self.assertEqual(run('--barcodes', 'x', '--pathogen', 'MPXV'), 'MPXV')

    def test_demix_custom_barcodes_pathogen_na(self):
        os.system('freyja demix freyja/data/test.tsv freyja/data/test.depth '
                  '--barcodes freyja/data/usher_barcodes.feather '
                  '--output test.custombarcodes.tsv')
        with open('test.custombarcodes.tsv') as f:
            reader = csv.reader(f, delimiter='\t')
            result = {row[0]: row[1] for row in reader if len(row) >= 2}
        self.assertEqual(result['pathogen'], 'n/a')

    def test_demix_with_vcf(self):
        os.system('freyja demix freyja/data/test.vcf freyja/data/test.depth \
                   --output test.demixed.tsv')
        self.assertTrue(file_exists('.', "test.demixed.tsv"))

    def test_demix_with_cutoff(self):
        os.system('freyja demix freyja/data/test.tsv freyja/data/test.depth \
                   --output test_demixed.tsv --depthcutoff 100 --lineageyml \
                   freyja/data/lineages.yml')
        self.assertTrue(file_exists('.',
                                    "test_demixed_collapsed_lineages.yml"))

    def test_cov_res(self):
        os.system('freyja cov-res --region_start 22000 --region_end 25000 \
                   --output test_cov_res')
        self.assertTrue(
            file_exists('.', "test_cov_res_collapsed_lineages.yml"))

    def test_covariants_assign(self):
        os.system('freyja covariants-assign \
                   freyja/data/covariants_example.tsv --demix_output \
                   --output test_covariants_assign')
        self.assertTrue(
            file_exists('.', "test_covariants_assign_collapsed_lineages.yml"))
        self.assertTrue(
            file_exists('.', "test_covariants_assign_demix.tsv"))
        self.assertTrue(
            file_exists('.', "test_covariants_assign_clusters.tsv"))
        self.assertTrue(
            file_exists('.', "test_covariants_assign_abundances.tsv"))

    def test_covariants_assign_groups(self):
        for assign_by in ('mrca', 'majority'):
            os.system(
                'freyja covariants-assign freyja/data/covariants_example.tsv'
                ' --groups freyja/data/example_lineage_groups.yml '
                f'--assign_by {assign_by} --max_missing 1 --max_extra 1 '
                '--unassigned drop '
                f'--output test_covariants_assign_{assign_by}')
            self.assertTrue(file_exists(
                '.', f"test_covariants_assign_{assign_by}"
                     "_group_abundances.tsv"))

    def test_plot(self):
        os.system('freyja plot freyja/data/aggregated_result.tsv \
                   --output test_plot.pdf')
        self.assertTrue(file_exists('.', "test_plot.pdf"))

    def test_plot_time(self):
        os.system('freyja plot freyja/data/test_sweep.tsv \
                   --times freyja/data/sweep_metadata.csv \
                   --output test_plot_time.pdf \
                   --config freyja/data/plot_config.yml --lineageyml \
                   freyja/data/lineages.yml --interval D')
        self.assertTrue(file_exists('.', "test_plot_time.pdf"))

    def test_growth_rate(self):
        os.system('freyja relgrowthrate freyja/data/test_sweep.tsv \
                   freyja/data/sweep_metadata.csv \
                   --output test_growth_rates.csv \
                   --config freyja/data/plot_config.yml \
                   --lineageyml freyja/data/lineages.yml')
        self.assertTrue(file_exists('.', "test_growth_rates.csv"))

    def test_dash(self):
        os.system('freyja dash freyja/data/test_sweep.tsv \
                   freyja/data/sweep_metadata.csv \
                   freyja/data/title.txt \
                   freyja/data/introContent.txt \
                   --lineageyml freyja/data/lineages.yml \
                   --output test_dash.html')
        self.assertTrue(file_exists('.', "test_dash.html"))

    def test_dash_export_data(self):
        os.system('freyja dash freyja/data/test_sweep.tsv \
                   freyja/data/sweep_metadata.csv \
                   freyja/data/title.txt \
                   freyja/data/introContent.txt \
                   --lineageyml freyja/data/lineages.yml \
                   --nboots 10 --export_data --pathogen RSVa \
                   --output test_dash_export.html')
        with open('test_dash_export_abundances.tsv') as f:
            rows = list(csv.DictReader(f, delimiter='\t'))
        self.assertEqual(list(rows[0].keys()),
                         ['pathogen', 'date', 'group_type', 'group',
                          'abundance', 'viral_load_scaled'])
        self.assertEqual({r['pathogen'] for r in rows}, {'RSVa'})
        self.assertEqual({r['group_type'] for r in rows},
                         {'lineage', 'variant'})
        # abundances on each date sum to 1 for each group_type
        totals = {}
        for r in rows:
            key = (r['date'], r['group_type'])
            totals[key] = totals.get(key, 0.) + float(r['abundance'])
        for total in totals.values():
            self.assertAlmostEqual(total, 1., places=4)

    def test_get_lineage_def(self):
        os.system('freyja get-lineage-def B.1.1.7 '
                  '--annot freyja/data/NC_045512_Hu-1.gff '
                  '--ref freyja/data/NC_045512_Hu-1.fasta '
                  '--output lineage_def.txt')
        self.assertTrue(file_exists('.', "lineage_def.txt"))
        with open('lineage_def.txt') as f:
            self.assertEqual(len(f.readlines()), 28)

    def test_boot(self):
        os.system('freyja boot '
                  'freyja/data/test.tsv freyja/data/test.depth '
                  '--nt 10 --nb 10 --output_base boot_output '
                  '--bootseed 10')
        self.assertTrue(file_exists('.', "boot_output_lineages.csv"))

    def test_ampstat(self):
        os.system('freyja ampliconstat '
                  '--primer freyja/data/ARTIC_V4-1.bed '
                  '--input_depth freyja/data/test.depth '
                  '--output_csv test.amplicon.csv '
                  '--output_plot test.amplicon.png')
        self.assertTrue(file_exists('.', "test.amplicon.csv"))
        self.assertTrue(file_exists('.', "test.amplicon.png"))


if __name__ == '__main__':
    unittest.main()
