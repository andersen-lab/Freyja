import os
import sys
import yaml
import click
import pandas as pd
import subprocess
from freyja.updates import get_pathogen_config

locDir = os.path.abspath(os.path.join(os.path.realpath(__file__), os.pardir))

# pull config info for non SARS-CoV-2 pathogens
pathogen_config = get_pathogen_config(os.path.join(locDir, 'data'))
pathogens = ['SARS-CoV-2'] + list(pathogen_config.keys())


__version__ = '2.0.8'


@click.group(context_settings={'show_default': True})
@click.version_option(__version__)
def cli():
    pass


def print_barcode_version(ctx, param, value):
    """
    Gets the barcode version used in the program
    """
    if not value or ctx.resilient_parsing:
        return
    locDir = os.path.abspath(os.path.join(os.path.realpath(__file__),
                             os.pardir))
    if '--barcodes' in sys.argv:
        barcodes = sys.argv[sys.argv.index('--barcodes')+1]
        click.echo('Using user-supplied barcodes at path:')
        click.echo(os.path.abspath(barcodes))
        ctx.exit()
    elif '--pathogen' not in sys.argv:
        click.echo('--pathogen option not provided, resorting'
                   ' to default (SARS-CoV-2)')
        f = open(os.path.join(
            locDir, 'data/last_barcode_update.txt'), 'r')
        click.echo("SARS-CoV-2 Barcode version:")
        click.echo(f.readline().strip())
        click.echo('Local barcode path:')
        click.echo(os.path.join(locDir, 'data/usher_barcodes.feather'))
        ctx.exit()
    elif '--pathogen' in sys.argv:
        pathogen = sys.argv[sys.argv.index('--pathogen')+1]
        if pathogen in pathogens:
            if pathogen == "SARS-CoV-2":
                f = open(os.path.join(
                    locDir, 'data/last_barcode_update.txt'), 'r')
                click.echo("SARS-CoV-2 Barcode version:")
                click.echo(f.readline().strip())
                click.echo('Local barcode path:')
                click.echo(os.path.join(locDir, 'data/usher_barcodes.feather'))
                ctx.exit()
            else:
                version = None
                parts = pathogen_config[pathogen][0]['barcodes'].split("/")
                pathogen_name = pathogen_config[pathogen][0]['name']
                output_format = parts[10].split(".")[1]
                # Find the version for this pathogen
                file_path = os.path.join(
                    locDir,
                    'data/last_barcode_update_other.txt')
                # make sure the pathogen version storing file exists
                if os.path.isfile(file_path):
                    barcode_filename = \
                        f"{pathogen_name}_barcodes.{output_format}"
                    barcode_path = os.path.join(locDir,
                                                'data',
                                                barcode_filename)
                    # extract the version
                    with open(file_path, "r") as f:
                        for line in f:
                            name, ver = line.strip().split(':', 1)
                            if name == pathogen_name:
                                version = ver
                                break
                    # Only print if the version exists
                    if version:
                        click.echo(version)
                        click.echo('Local barcode path:')
                        click.echo(barcode_path)
                    # if no version, ask user to update
                    else:
                        print("please use the update"
                              " command to pull barcodes first.")
                        sys.exit()
                # if the pathogen storing file does not exist at all update
                else:
                    print("please use the update"
                          " command to pull barcodes first.")
                    sys.exit()
                ctx.exit()
        else:
            # if the listed pathogen doesn't exist
            click.echo('Pathogen not in available list (see'
                       ' freyja-barcodes repo).'
                       ' May require re-running freyja update.')
            click.echo(f"Available pathogens:{pathogens}")
            ctx.exit()


@cli.command()
@click.option('--version', is_flag=True, callback=print_barcode_version,
              expose_value=False, is_eager=True, show_default=True,
              help="get barcode version, "
              "returns filename for custom barcodes. Requires --pathogen"
              " option to get version info")
@click.argument('variants', type=click.Path(exists=True))
@click.argument('depths', type=click.Path(exists=True))
@click.option('--eps', default=1e-3,
              help='minimum abundance to include for each'
                   ' lineage', show_default=True)
@click.option('--barcodes', default='',
              help='Path to custom barcode file')
@click.option('--meta', default='',
              help='custom lineage to variant metadata file')
@click.option('--output', default='demixing_result.tsv',
              help='Output file',
              type=click.Path(exists=False), show_default=True)
@click.option('--covcut', default=10,
              help='calculate percent of sites with n or greater reads',
              show_default=True)
@click.option('--confirmedonly', is_flag=True,
              help="exclude unconfirmed lineages",
              default=False, show_default=True)
@click.option('--depthcutoff', default=0,
              help='exclude sites with coverage depth below this value and'
              ' group identical barcodes', show_default=True)
@click.option('--lineageyml', default='',
              help='lineage hierarchy file in a yaml format')
@click.option('--adapt', default=0.,
              help='adaptive lasso penalty parameter',
              show_default=True)
@click.option('--a_eps', default=1E-8,
              help='adaptive lasso parameter, hard threshold',
              show_default=True)
@click.option('--region_of_interest', default='',
              help='JSON file containing region(s) of interest'
                   ' for which to compute additional coverage estimates')
@click.option('--relaxedmrca', is_flag=True, default=False,
              help='for use with depth cutoff,'
              ' clusters are assigned robust mrca to handle outliers',
              show_default=True)
@click.option('--relaxedthresh', default=0.9,
              help='associated threshold for robust mrca function',
              show_default=True)
@click.option('--solver', default='CLARABEL',
              help='solver used for estimating lineage prevalence',
              show_default=True)
@click.option('--max-solver-threads', default=1, type=int,
              help='maximum number of threads for multithreaded demix'
              ' solvers (0 to choose automatically)', show_default=True)
@click.option('--verbose-solver', is_flag=True,
              help='enable solver verbosity')
@click.option('--pathogen', type=click.Choice(pathogens),
              default='SARS-CoV-2',
              help='Pathogen of interest.' +
              ' Not used if using --barcodes option.',
              show_default=True)
@click.option('--autoadapt', default=False,
              is_flag=True,
              help='use error profile to set adapt',
              show_default=True)
@click.option('--freqcol', default='AF',
              help='Frequency column name in the vcf file',
              show_default=True)
def demix(variants, depths, output, eps, barcodes, meta,
          covcut, confirmedonly, depthcutoff, lineageyml,
          adapt, a_eps, region_of_interest,
          relaxedmrca, relaxedthresh, solver, max_solver_threads,
          verbose_solver, pathogen, autoadapt, freqcol):
    """
    Generate relative lineage abundances from VARIANTS and DEPTHS
    """
    from freyja.sample_deconv import (build_mix_and_depth_arrays,
                                      buildLineageMap,
                                      map_to_constellation,
                                      reindex_dfs, solve_demixing_problem
                                      )
    from freyja.utils import (collapse_barcodes,
                              get_barcode_version,
                              get_pathogen_label,
                              load_barcodes,
                              validate_lineage_parents)
    locDir = os.path.abspath(os.path.join(os.path.realpath(__file__),
                             os.pardir))
    altname = '' if pathogen == 'SARS-CoV-2' else \
              pathogen_config[pathogen][0]['name']
    if pathogen != 'SARS-CoV-2' and pathogen != '':
        barcode_url = pathogen_config[pathogen][0]['barcodes']
        parts = barcode_url.split("/")
        output_format = parts[10].split(".")[1]
    else:
        output_format = 'feather'
    df_barcodes = load_barcodes(barcodes, pathogen,
                                altname, output_format)

    if isinstance(df_barcodes, bool):
        print('Barcode not available, please download with freyja update')
        sys.exit()

    if confirmedonly:
        confirmed = [dfi for dfi in df_barcodes.index
                     if 'proposed' not in dfi and 'misc' not in dfi]
        df_barcodes = df_barcodes.loc[confirmed, :]

    # drop intra-lineage diversity naming (keeps separate barcodes)
    indexSimplified = [dfi.split('_')[0] for dfi in df_barcodes.index]
    df_barcodes = df_barcodes.loc[indexSimplified, :]

    if depthcutoff != 0:
        df_depth = pd.read_csv(depths, sep='\t', header=None, index_col=1)
        if lineageyml == '':
            print(f"Using default lineage hierarchy yml for {pathogen}")
            if pathogen == 'SARS-CoV-2':
                lineageyml = os.path.join(locDir, 'data/lineages.yml')
                validate_lineage_parents(lineageyml)
            else:
                try:
                    lineageyml = os.path.join(locDir,
                                              f'data/{altname}_lineages.yml')
                    validate_lineage_parents(lineageyml)
                except FileNotFoundError as e:
                    e.strerror = f'No lineage yml for {pathogen} found. ' + \
                        'It may need to be developed if ' + \
                        'not already present on freyja-barcodes.'
                    raise e
        else:
            validate_lineage_parents(lineageyml)
        df_barcodes = collapse_barcodes(df_barcodes, df_depth, depthcutoff,
                                        lineageyml, locDir, output,
                                        relaxedmrca, relaxedthresh,
                                        altname, pathogen)
    muts = list(df_barcodes.columns)
    mapDict = buildLineageMap(meta)
    print('building mix/depth matrices')
    # assemble data from (possibly) mixed samples
    if autoadapt:
        mix, depths_, cov, adapt = \
            build_mix_and_depth_arrays(variants,
                                       depths,
                                       muts,
                                       covcut,
                                       autoadapt,
                                       freqcol,
                                       region_of_interest)
    else:
        mix, depths_, cov, _ = build_mix_and_depth_arrays(variants,
                                                          depths,
                                                          muts,
                                                          covcut,
                                                          autoadapt,
                                                          freqcol,
                                                          region_of_interest)
    df_barcodes, mix, depths_ = reindex_dfs(df_barcodes, mix, depths_)
    print('demixing')
    sample_strains, abundances, error = solve_demixing_problem(
        df_barcodes,
        mix,
        depths_,
        eps,
        adapt,
        a_eps,
        solver,
        max_solver_threads,
        verbose_solver
    )
    # merge intra-lineage diversity if multiple hits.
    if len(set(sample_strains)) < len(sample_strains):
        localDict = {}
        for jj, lin in enumerate(sample_strains):
            if lin not in localDict.keys():
                localDict[lin] = abundances[jj]
            else:
                localDict[lin] += abundances[jj]
        # ensure descending order
        localDict = dict(sorted(localDict.items(),
                                key=lambda x: x[1],
                                reverse=True))
        sample_strains = list(localDict.keys())
        abundances = list(localDict.values())

    localDict = map_to_constellation(sample_strains, abundances, mapDict)

    # assemble into series and write.
    sols_df = pd.Series(data=(localDict, sample_strains, abundances,
                              error, cov),
                        index=['summarized', 'lineages',
                        'abundances', 'resid', 'coverage'],
                        name=mix.name)
    # convert lineage/abundance readouts to single line strings
    sols_df['lineages'] = ' '.join(sols_df['lineages'])
    sols_df['abundances'] = ['%.8f' % ab for ab in sols_df['abundances']]
    sols_df['abundances'] = ' '.join(sols_df['abundances'])
    sols_df['pathogen'] = get_pathogen_label(barcodes, pathogen)
    sols_df['barcode_version'] = get_barcode_version(barcodes, pathogen,
                                                     altname)
    sols_df['freyja_version'] = __version__
    sols_df.to_csv(output, sep='\t')


@cli.command()
@click.option('--outdir', default='',
              help='Output directory to save updated files.' +
              'if this option is used, the barcodes are only' +
              'downloaded to the directory specified.')
@click.option('--noncl', is_flag=True, default=True,
              help='only include lineages that are '
                   'confirmed by cov-lineages',
              show_default=True)
@click.option('--buildlocal', is_flag=True, default=False,
              help='Perform barcode building locally' +
              '(only available for SARS-CoV-2)',
              show_default=True)
@click.option('--pathogen', type=click.Choice(pathogens),
              default='SARS-CoV-2',
              help='Pathogen to provide update for',
              show_default=True)
def update(outdir, noncl, buildlocal, pathogen):
    """
    Update to the most recent barcodes and curated lineage data
    """
    from freyja.updates import (convert_tree, download_barcodes,
                                download_tree, get_cl_lineages,
                                get_curated_lineage_data,
                                download_config)
    from freyja.convert_paths2barcodes import sortFun
    locDir = os.path.abspath(os.path.join(os.path.realpath(__file__),
                             os.pardir))

    if outdir != '':
        # User specified directory
        locDir = outdir
    else:
        locDir = os.path.join(locDir, 'data')

    print('Getting outbreak data')
    download_config(locDir)
    get_curated_lineage_data(locDir, pathogen)
    get_cl_lineages(locDir, pathogen)
    # # get data from UShER
    if buildlocal:
        from freyja.convert_paths2barcodes import (check_mutation_chain,
                                                   convert_to_barcodes,
                                                   parse_tree_paths,
                                                   reversion_checking)
        print('Downloading a new global tree')
        download_tree(locDir)
        print("Converting tree info to barcodes")
        convert_tree(locDir)  # returns paths for each lineage
        # Now parse into barcode form
        lineagePath = os.path.join(os.curdir, "lineagePaths.txt")
        print('Building barcodes from global phylogenetic tree')
        df = pd.read_csv(lineagePath, sep='\t')
        df = parse_tree_paths(df)
        df_barcodes = convert_to_barcodes(df)
        df_barcodes = reversion_checking(df_barcodes)
        df_barcodes = check_mutation_chain(df_barcodes)

        # as default:
        # since usher tree can be ahead of cov-lineages,
        # we drop lineages not in cov-lineages
        if noncl:
            # read linages.yml file
            with open(os.path.join(locDir, 'lineages.yml'), 'r') as f:
                try:
                    lineages_yml = yaml.safe_load(f)
                except yaml.YAMLError as exc:
                    raise ValueError('Error in lineages.yml file: ' + str(exc))
            lineageNames = [lineage['name'] for lineage in lineages_yml]
            df_barcodes = df_barcodes.loc[df_barcodes.index.isin(lineageNames)]
        else:
            print("Including lineages not yet in cov-lineages.")
        df_barcodes.reset_index().to_feather(
            os.path.join(locDir, 'usher_barcodes.feather'))

        dictMuts = {}
        for lin in df_barcodes.index:
            muts = sorted([df_barcodes.columns[m0]
                           for m0, v in enumerate(df_barcodes.loc[lin])
                           if v > 0], key=sortFun)
            dictMuts[lin] = muts

        import json
        jpath = os.path.join(locDir, "lineage_mutations.json")
        with open(jpath, "w") as outfile:
            json.dump(dictMuts, outfile, indent=4)

        # delete files generated along the way that aren't needed anymore
        print('Cleaning up')
        os.remove(lineagePath)
        os.remove(os.path.join(locDir, "public-latest.all.masked.pb.gz"))
    else:
        print('Downloading barcodes')
        download_barcodes(locDir, pathogen)


@cli.command()
@click.option('--pb', type=click.Path(exists=True),
              help='protobuf tree', show_default=True)
@click.option('--outdir', type=click.Path(exists=False),
              help='Output directory save updated files',
              show_default=True)
@click.option('--redo', is_flag=True, default=False,
              help='Allow for overwriting of output directory',
              show_default=True)
@click.option('--noncl', is_flag=True, default=True,
              help='only include lineages that are'
                   'confirmed by cov-lineages', show_default=True)
@click.option('--pathogen', type=click.Choice(pathogens + ['manual']),
              default='SARS-CoV-2',
              help='Pathogen of interest',
              show_default=True)
@click.option('--format', default='feather',
              type=click.Choice(['feather', 'csv']),
              show_default=True)
def barcode_build(pb, outdir, redo, noncl, pathogen, format):
    """
    Build barcodes from a custom protobuf tree
    """
    from freyja.convert_paths2barcodes import (check_mutation_chain,
                                               convert_to_barcodes,
                                               parse_tree_paths,
                                               reversion_checking,
                                               sortFun)
    from freyja.updates import (convert_tree_custom,
                                get_cl_lineages,
                                get_curated_lineage_data)
    locDir = os.path.abspath(os.path.join(os.path.realpath(__file__),
                             os.pardir))
    locDir = outdir
    if os.path.exists(locDir) and not redo:
        print(f"Directory '{locDir}' already exists."
              " Exiting program to prevent overwriting.")
        sys.exit()  # Exit the program if the directory exists
    elif not os.path.exists(locDir):
        os.makedirs(locDir)  # Create the directory if it does not exist
        print(f"Directory '{locDir}' created successfully.")
    if pathogen == "SARS-CoV-2":
        get_curated_lineage_data(locDir, pathogen)
    get_cl_lineages(locDir, pathogen)
    print("Converting tree info to barcodes")
    convert_tree_custom(pb)  # returns paths for each lineage
    # Now parse into barcode form
    print(os.curdir)
    lineagePath = os.path.join(os.curdir, "lineagePaths.txt")
    print('Building barcodes from global phylogenetic tree')
    df = pd.read_csv(lineagePath, sep='\t')
    df = parse_tree_paths(df)
    df_barcodes = convert_to_barcodes(df)
    df_barcodes = reversion_checking(df_barcodes)
    df_barcodes = check_mutation_chain(df_barcodes)

    # as default:
    # since usher tree can be ahead of cov-lineages,
    # we drop lineages not in cov-lineages
    if noncl and pathogen == "SARS-CoV-2":
        # read linages.yml file
        with open(os.path.join(locDir, 'lineages.yml'), 'r') as f:
            try:
                lineages_yml = yaml.safe_load(f)
            except yaml.YAMLError as exc:
                raise ValueError('Error in lineages.yml file: ' + str(exc))
        lineageNames = [lineage['name'] for lineage in lineages_yml]
        df_barcodes = df_barcodes.loc[df_barcodes.index.isin(lineageNames)]
    else:
        print("Including lineages not yet in cov-lineages.")
    if format == 'csv':
        df_barcodes.to_csv(os.path.join(locDir, 'usher_barcodes.csv'))
    else:
        df_barcodes.reset_index().to_feather(
            os.path.join(locDir, 'usher_barcodes.feather'))
    dictMuts = {}
    for lin in df_barcodes.index:
        muts = sorted([df_barcodes.columns[m0]
                       for m0, v in enumerate(df_barcodes.loc[lin])
                       if v > 0], key=sortFun)
        dictMuts[lin] = muts

    import json
    jpath = os.path.join(locDir, "lineage_mutations.json")
    with open(jpath, "w") as outfile:
        json.dump(dictMuts, outfile, indent=4)

    # delete files generated along the way that aren't needed anymore
    print('Cleaning up')
    os.remove(lineagePath)


@cli.command()
@click.argument('lineage', type=str)
@click.option('--barcodes', default='data/usher_barcodes.feather',
              help='Path to custom barcode file', show_default=True)
@click.option('--annot', default=None,
              help='Path to annotation file in gff3 format. '
              'If included, shows amino acid mutations. ')
@click.option('--ref', default=None,
              help='Reference file in fasta format. '
              'Required to display amino acid mutations',
              show_default=True)
@click.option('--output', default=None,
              help='Output file to save lineage definition. '
              'Defaults to stdout.')
def get_lineage_def(lineage, barcodes, annot, ref, output):
    """
    Get the mutations defining a LINEAGE of interest
    from provided barcodes
    """
    from freyja.read_analysis_tools import parse_gff, translate_snps

    if 'data/usher' in barcodes:
        barcodes = os.path.join(locDir, barcodes)

    if barcodes.endswith('csv'):
        df = pd.read_csv(barcodes, index_col=0)
    elif barcodes.endswith('feather'):
        df = pd.read_feather(barcodes).set_index('index')
    else:
        raise ValueError('only csv and feather formats supported')

    try:
        target = df.loc[lineage]
    except KeyError:
        raise KeyError(f'Lineage "{lineage}" not found in barcodes')
    target = target[target > 0]
    target_muts = list(target.index)

    if annot is not None:
        if ref is None:
            raise ValueError('Both annot and ref must be provided '
                             'to show amino acid mutations')
        else:
            gene_positions = parse_gff(annot)
            aa_mut = translate_snps(target_muts, ref, gene_positions)
            target_muts = [f'{mut}({aa_mut[mut]})' if aa_mut[mut] is not None
                           else f'{mut}' for mut in target_muts]

    target_muts = sorted(target_muts, key=lambda x: int(x.split('(')[0][1:-1]))
    target_muts = '\n'.join(target_muts)

    if output is not None:
        with open(output, 'w') as f:
            f.write(target_muts)
    else:
        print(target_muts)
    return target_muts


@cli.command()
@click.argument('bamfile',
                type=click.Path(exists=True))
@click.option('--ref', help='Reference file in fasta format',
              default='data/NC_045512_Hu-1.fasta',
              type=click.Path(), show_default=True)
@click.option('--variants', help='Variant calling output file',
              type=click.Path(), show_default=True)
@click.option('--depths', help='Sequencing depth output file',
              type=click.Path(), show_default=True)
@click.option('--refname', help='Ref name (for bams with multiple sequences)',
              default='')
@click.option('--minq', help='Minimum base quality score',
              default=20)
@click.option('--annot', help='provide an annotation file in gff3 format',
              default='')
@click.option('--varthresh', help='Variant frequency threshold', default=0.0,
              show_default=True)
def variants(bamfile, ref, variants, depths, refname, minq, annot, varthresh):
    """
    Perform variant calling using samtools and iVar on a BAMFILE
    """
    locDir = os.path.abspath(os.path.join(os.path.realpath(__file__),
                             os.pardir))

    if ref == 'data/NC_045512_Hu-1.fasta':
        ref = os.path.join(locDir, ref)

    if len(refname) == 0:
        bashCmd = f"samtools mpileup -aa -A -d 600000 -Q {minq} -q 0 -B -f "\
                  f"{ref} {bamfile} | tee >(cut -f1-4 > {depths}) |"\
                  f" ivar variants -p {variants} -q {minq} -t {varthresh}"\
                  f" -r {ref}"
    else:
        bashCmd = f"samtools mpileup -aa -A -d 600000 -Q {minq} -q 0 -B -f "\
                  f"{ref} {bamfile} -r {refname} | tee >(cut -f1-4 > {depths}"\
                  f") | ivar variants -p {variants} -q {minq} -t {varthresh}"\
                  f" -r {ref}"
    if len(annot) > 0:
        print('Including annotation')
        bashCmd = bashCmd + f" -g {annot}"
    print(bashCmd)
    sys.stdout.flush()  # force python to flush
    completed = subprocess.run(bashCmd, shell=True, executable="/bin/bash",
                               stdout=subprocess.PIPE)
    sys.exit(completed.returncode)


@cli.command()
@click.argument('variants', type=click.Path(exists=True))
@click.argument('depths', type=click.Path(exists=True))
@click.option('--nb', default=100,
              help='number of times bootstrapping is performed',
              show_default=True)
@click.option('--nt', default=1,
              help='max number of cpus to use',
              show_default=True)
@click.option('--eps', default=1e-3,
              help='minimum abundance to include',
              show_default=True)
@click.option('--barcodes', default='',
              help='custom barcode file',
              )
@click.option('--meta', default='',
              help='custom lineage to variant metadata file',
              )
@click.option('--output_base', default='test',
              help='Output file basename',
              type=click.Path(exists=False), show_default=True)
@click.option('--boxplot', default='',
              help='file format of boxplot output (e.g. pdf or png)')
@click.option('--confirmedonly', is_flag=True,
              help="exclude unconfirmed lineages",
              default=False, show_default=True)
@click.option('--rawboots', is_flag=True, default=False,
              help='return raw bootstraps', show_default=True)
@click.option('--lineageyml', default='',
              help='lineage hierarchy file in yaml format',
              )
@click.option('--depthcutoff', default=0,
              help='exclude sites with coverage depth below this value and'
              'group identical barcodes', show_default=True)
@click.option('--relaxedmrca', is_flag=True, default=False,
              help='for use with depth cutoff,'
              'clusters are assigned robust mrca to handle outliers',
              show_default=True)
@click.option('--relaxedthresh', default=0.9,
              help='associated threshold for robust mrca function',
              show_default=True)
@click.option('--bootseed', default=0,
              help='set seed for bootstrap generation',
              show_default=True)
@click.option('--solver', default='CLARABEL',
              help='solver used for estimating lineage prevalence',
              show_default=True)
@click.option('--pathogen', type=click.Choice(pathogens),
              default='SARS-CoV-2',
              help='Pathogen of interest.' +
              'Not used if using --barcodes option.',
              show_default=True)
@click.option('--autoadapt', default=False,
              is_flag=True,
              help='use error profile to set adapt',
              show_default=True)
@click.option('--freqcol', default='AF',
              help='Frequency column name in the vcf file',
              show_default=True)
@click.option('--region_of_interest', default='',
              help='JSON file containing region(s) of interest'
                   ' for which to compute additional coverage estimates')
def boot(variants, depths, output_base, eps, barcodes, meta,
         nb, nt, boxplot, confirmedonly, lineageyml, depthcutoff,
         rawboots, relaxedmrca, relaxedthresh, bootseed,
         solver, pathogen, autoadapt, freqcol, region_of_interest):
    """
    Perform bootstrapping method for freyja using VARIANTS and DEPTHS
    """
    from freyja.utils import load_barcodes
    from freyja.sample_deconv import (build_mix_and_depth_arrays,
                                      buildLineageMap,
                                      perform_bootstrap,
                                      reindex_dfs)
    altname = '' if pathogen == 'SARS-CoV-2' else \
              pathogen_config[pathogen][0]['name']
    if pathogen != 'SARS-CoV-2' and pathogen != '':
        barcode_url = pathogen_config[pathogen][0]['barcodes']
        parts = barcode_url.split("/")
        output_format = parts[10].split(".")[1]
    else:
        output_format = 'feather'
    df_barcodes = load_barcodes(barcodes, pathogen,
                                altname, output_format)

    if confirmedonly:
        confirmed = [dfi for dfi in df_barcodes.index
                     if 'proposed' not in dfi and 'misc' not in dfi]
        df_barcodes = df_barcodes.loc[confirmed, :]

    # drop intra-lineage diversity naming (keeps separate barcodes)
    indexSimplified = [dfi.split('_')[0] for dfi in df_barcodes.index]
    df_barcodes = df_barcodes.loc[indexSimplified, :]

    df_depths = pd.read_csv(depths, sep='\t', header=None, index_col=1)
    if depthcutoff != 0:
        from freyja.utils import collapse_barcodes
        df_barcodes = collapse_barcodes(
            df_barcodes, df_depths, depthcutoff,
            lineageyml, locDir, output_base,
            relaxedmrca, relaxedthresh, altname,
            pathogen)

    muts = list(df_barcodes.columns)
    mapDict = buildLineageMap(meta)
    print('building mix/depth matrices')
    # assemble data from (possibly) mixed samples
    covcut = 10  # set value, coverage estimate not returned to user from boot
    mix, depths_, cov, adapt = build_mix_and_depth_arrays(variants,
                                                          depths,
                                                          muts,
                                                          covcut,
                                                          autoadapt,
                                                          freqcol,
                                                          region_of_interest)
    print('demixing')
    df_barcodes, mix, depths_ = reindex_dfs(df_barcodes, mix, depths_)
    lin_df, constell_df = perform_bootstrap(df_barcodes, mix, depths_,
                                            nb, eps, nt, mapDict, muts,
                                            boxplot, output_base, bootseed,
                                            solver)
    if rawboots:
        lin_df.to_csv(output_base + '_lineages_boot.csv')
        constell_df.to_csv(output_base + '_summarized_boot.csv')

    q = [0.025, 0.05, 0.25, 0.5, 0.75, 0.95, 0.975]
    lin_out = lin_df.quantile(q)
    constell_out = constell_df.quantile(q)

    lin_out.to_csv(output_base + '_lineages.csv')
    constell_out.to_csv(output_base + '_summarized.csv')


@cli.command()
@click.argument('results', type=click.Path(exists=True))
@click.option('--ext', default='',
              help='file extension option, e.g. X.ext',
              )
@click.option('--output',
              help="name for aggregated results",
              default='aggregated_result.tsv',
              type=click.Path(exists=False), show_default=True)
def aggregate(results, ext, output):
    """
    Aggregates all demix data in RESULTS directory
    """
    import glob
    from freyja.utils import agg

    if ext != '':
        results_ = [fn for fn in glob.glob(results + '*' + ext)]
    else:
        results_ = [results + fn for fn in os.listdir(results)]
    df_demix = agg(results_)
    df_demix.to_csv(output, sep='\t')


@cli.command()
@click.argument('agg_results',
                type=click.Path(exists=True))
@click.option('--lineages',
              help="modify lineage breakdown",
              is_flag=True, show_default=True)
@click.option('--times',
              help="provide sample collection information,"
                   "check data/times_metadata.csv "
                   "for additional information",
              default='')
@click.option('--interval',
              help="define whether the intervals are"
                   " calculated daily D or monthly M "
                   "use with --windowsize",
              default='MS', show_default=True)
@click.option('--config',
              help="allows users to control the colors"
                   " and grouping of lineages in the plot",
              default=None,
              show_default=True)
@click.option('--mincov', default=60.,
              help='min genome coverage included',
              show_default=True)
@click.option('--output',
              default='mix_plot.pdf',
              help='specify output file name', show_default=True)
@click.option('--windowsize',
              help="width of the rolling average window"
                   "for interval calculation",
              default=14, show_default=True)
@click.option('--lineageyml',
              default='',
              help='Custom lineage hierarchy file')
@click.option('--thresh',
              default=0.01,
              help='pass a minimum lineage abundance')
@click.option('--writegrouped',
              default='',
              help='path to write grouped lineage data')
@click.option('--pathogen', type=click.Choice(pathogens),
              default='SARS-CoV-2',
              help='Pathogen of interest.' +
              'Not used if using --lineageyml option.',
              show_default=True)
def plot(agg_results, lineages, times, interval, output, windowsize,
         config, mincov, lineageyml, thresh, writegrouped, pathogen):
    """
    Create plot from AGG_RESULTS
    """
    from freyja.utils import (checkConfig,
                              makePlot_simple, makePlot_time,
                              read_lineage_file)
    agg_df = pd.read_csv(agg_results, skipinitialspace=True, sep='\t',
                         index_col=0)
    # drop poor quality samples
    if 'coverage' in agg_df.columns:
        agg_df = agg_df[agg_df['coverage'] > mincov]
    else:
        print('WARNING: Freyja should be updated \
to include coverage estimates.')

    if agg_df.shape[0] == 0:
        print('ERROR: No samples matching coverage requirements, \
so no plot will be generated. Try changing --mincov threshold.')
        exit()
    if config is not None:
        with open(config, "r") as f:
            try:
                config = yaml.safe_load(f)
            except yaml.YAMLError as exc:
                raise ValueError('Error in config file: ' + str(exc))

    # convert lineages_yml to a dictionary where the lineage names are the
    # keys.
    lineage_info = read_lineage_file(lineageyml, locDir, pathogen)

    if config is not None:
        config = checkConfig(config)
    else:
        config = {}
    agg_df['abundances'] = agg_df['abundances'].astype(str)
    agg_df['summarized'] = agg_df['summarized'].astype(str)
    agg_df = agg_df[agg_df['summarized'] != '[]']
    if times == '':
        # make basic plot, without time info
        makePlot_simple(agg_df, lineages, output, config, lineage_info,
                        thresh, writegrouped)
    else:
        # make time aware plot
        times_df = pd.read_csv(times, skipinitialspace=True,
                               index_col=0)
        times_df['sample_collection_datetime'] = \
            pd.to_datetime(times_df['sample_collection_datetime'])
        makePlot_time(agg_df, lineages, times_df, interval, output,
                      windowsize, config, lineage_info, thresh,
                      writegrouped)


@cli.command()
@click.argument('agg_results',
                type=click.Path(exists=True))
@click.argument('metadata',
                type=click.Path(exists=True))
@click.argument('title',
                type=click.Path(exists=True))
@click.argument('intro',
                type=click.Path(exists=True))
@click.option('--thresh',
              help="minimum lineage abundance",
              default=0.01,
              show_default=True)
@click.option('--headerColor',
              default='#2fdcf5',
              help='color of header',
              show_default=True)
@click.option('--bodyColor',
              default='#ffffff',
              help='color of body',
              show_default=True)
@click.option('--scale_by_viral_load',
              is_flag=True,
              help='scale by viral load',
              show_default=True)
@click.option('--nboots',
              default=1000,
              help='Number of Bootstrap iterations',
              show_default=True)
@click.option('--serial_interval',
              default=5.5,
              help='Serial Interval',
              show_default=True)
@click.option('--config', default=None,
              help='control the colors and grouping of '
                   'lineages in the plot',
              show_default=True)
@click.option('--mincov',
              default=60.,
              help='min genome coverage included',
              show_default=True)
@click.option('--output', default='mydashboard.html',
              help='Output html file', show_default=True)
@click.option('--days', default=56,
              help='specify number of days for growth calculation',
              show_default=True)
@click.option('--grthresh',
              default=0.001,
              help='minimum prevalence to calculate'
                   ' relative growth rate for', show_default=True)
@click.option('--lineageyml', default='',
              help='custom lineage hierarchy file')
@click.option('--keep_plot_files', is_flag=True,
              help='keep the intermediate html '
                   'for the core plot', show_default=True)
@click.option('--pathogen', type=click.Choice(pathogens),
              default='SARS-CoV-2',
              help='Pathogen of interest.' +
              'Not used if using --lineageyml option.',
              show_default=True)
def dash(agg_results, metadata, title, intro, thresh, headercolor, bodycolor,
         scale_by_viral_load, nboots, serial_interval, config, mincov, output,
         days, lineageyml, grthresh, keep_plot_files, pathogen):
    agg_df = pd.read_csv(agg_results, skipinitialspace=True, sep='\t',
                         index_col=0)
    """
    Create a dashboard web page using AGG_RESULTS, METADATA, TITLE and INTRO
    """
    from freyja.utils import (checkConfig, make_dashboard, read_lineage_file)
    # drop poor quality samples
    if 'coverage' in agg_df.columns:
        agg_df = agg_df[agg_df['coverage'] > mincov]
    else:
        print('WARNING: Freyja should be updated ' +
              'to include coverage estimates.')
    agg_df = agg_df[agg_df['summarized'] != '[]']

    meta_df = pd.read_csv(metadata, index_col=0)
    if 'viral_load' not in meta_df.columns:
        viral_load_present = False
    else:
        viral_load_present = True
    meta_df['sample_collection_datetime'] = \
        pd.to_datetime(meta_df['sample_collection_datetime'])
    # read in inputs
    with open(title, "r") as f:
        titleText = ''.join(f.readlines())
    with open(intro, "r") as f:
        introText = ''.join(f.readlines())
    if config is not None:
        with open(config, "r") as f:
            try:
                config = yaml.safe_load(f)
            except yaml.YAMLError as exc:
                raise ValueError('Error in config file: ' + str(exc))

    lineage_info = read_lineage_file(lineageyml, locDir, pathogen)
    if config is not None:
        config = checkConfig(config)
    else:
        config = {}
    make_dashboard(agg_df, meta_df, thresh, titleText, introText,
                   output, headercolor, bodycolor, scale_by_viral_load, config,
                   lineage_info, nboots, serial_interval, days, grthresh,
                   keep_plot_files, viral_load_present)


@cli.command()
@click.argument('agg_results',
                type=click.Path(exists=True))
@click.argument('metadata',
                type=click.Path(exists=True))
@click.option('--thresh', default=0.01,
              help='min lineage abundance in plot', show_default=True)
@click.option('--scale_by_viral_load', is_flag=True,
              help='scale by viral load', show_default=True)
@click.option('--nboots', default=1000,
              help='Number of Bootstrap iterations', show_default=True)
@click.option('--serial_interval', default=5.5,
              help='Serial Interval', show_default=True)
@click.option('--config', default=None,
              help='control the colors and grouping'
                   ' of lineages in the plot', show_default=True)
@click.option('--mincov', default=60.,
              help='min genome coverage included', show_default=True)
@click.option('--output', default='rel_growth_rates.csv',
              help='Output html file', show_default=True)
@click.option('--days', default=56,
              help='number of days for growth calculation',
              show_default=True)
@click.option('--grthresh', default=0.001,
              help='minimum prevalence to calculate relative'
                   ' growth rate for', show_default=True)
@click.option('--lineageyml', default='',
              help='lineage hierarchy file')
@click.option('--pathogen', type=click.Choice(pathogens),
              default='SARS-CoV-2',
              help='Pathogen of interest.' +
              'Not used if using --lineageyml option.',
              show_default=True)
def relgrowthrate(agg_results, metadata, thresh, scale_by_viral_load, nboots,
                  serial_interval, config, mincov, output, days, grthresh,
                  lineageyml, pathogen):
    """
    Calculates relative growth rates for each lineage using AGG_RESULTS and
    METADATA
    """
    from freyja.utils import (calc_rel_growth_rates, checkConfig,
                              get_abundance, read_lineage_file)
    agg_df = pd.read_csv(agg_results, skipinitialspace=True, sep='\t',
                         index_col=0)

    # drop poor quality samples
    if 'coverage' in agg_df.columns:
        agg_df = agg_df[agg_df['coverage'] > mincov]
    else:
        print('WARNING: Freyja should be updated ' +
              'to include coverage estimates.')
    agg_df = agg_df[agg_df['summarized'] != '[]']

    meta_df = pd.read_csv(metadata, index_col=0)
    meta_df['sample_collection_datetime'] = \
        pd.to_datetime(meta_df['sample_collection_datetime'])
    if config is not None:
        with open(config, "r") as f:
            try:
                config = yaml.safe_load(f)
            except yaml.YAMLError as exc:
                raise ValueError('Error in config file: ' + str(exc))

    lineage_info = read_lineage_file(lineageyml, locDir, pathogen)
    if config is not None:
        config = checkConfig(config)
    else:
        config = {}
    df_ab_lin, df_ab_sum, dates_to_keep = get_abundance(agg_df, meta_df,
                                                        thresh,
                                                        scale_by_viral_load,
                                                        config, lineage_info)
    calc_rel_growth_rates(df_ab_lin.copy(deep=True), nboots,
                          serial_interval, output, daysIncluded=days,
                          thresh=grthresh)


@cli.command()
@click.argument('query_mutations',
                type=click.Path(exists=True))
@click.argument('input_bam', type=click.Path(exists=True))
@click.option('--output', default='extracted.bam',
              help='path to save extracted reads', show_default=True)
@click.option('--same_read', is_flag=True,
              help='include to specify that query reads must all'
                   ' occur on the same read', show_default=True)
def extract(query_mutations, input_bam, output, same_read):
    """
    Extracts reads from INPUT_BAM containing one or more QUERY_MUTATIONS
    """
    from freyja.read_analysis_tools import extract as _extract
    _extract(query_mutations, input_bam, output, same_read)


@cli.command()
@click.argument('query_mutations',
                type=click.Path(exists=True))
@click.argument('input_bam', type=click.Path(exists=True))
@click.argument('min_site', default=0)
@click.argument('max_site', default=29903)
@click.option('--output', default='filtered.bam',
              help='path to save filtered reads', show_default=True)
def filter(query_mutations, input_bam, min_site, max_site, output):
    """
    Excludes reads from INPUT_BAM containing one or more QUERY_MUTATIONS
    between MIN_SITE and MAX_SITE (genomic coordinates)
    """
    from freyja.read_analysis_tools import filter as _filter

    _filter(query_mutations, input_bam, min_site, max_site, output)


@cli.command()
@click.argument('input_bam',
                type=click.Path(exists=True))
@click.option('--reference', type=click.Path(),
              default='data/NC_045512_Hu-1.fasta', show_default=True)
@click.option('--annot', type=click.Path(),
              default='data/NC_045512_Hu-1.gff',
              help=('path to gff file corresponding to reference genome'),
              show_default=True)
@click.option('--start_site', default=0, help='minimum genomic coordinate to '
              'consider', show_default=True)
@click.option('--end_site', default=None, help='maximum genomic coordinate'
              'to consider (defaults to full genome)', show_default=True)
@click.option('--output', default='covariants.tsv', show_default=True)
@click.option('--min_quality', default=20,
              help='minimum quality for a base to be considered',
              show_default=True)
@click.option('--min_depth', default=10,
              help='minimum count for a set of mutations to be saved',
              show_default=True)
@click.option('--threads', default=1, help='number of threads to use',
              show_default=True)
def covariants(input_bam, start_site, end_site, output,
               reference, annot, min_quality, min_depth, threads):
    """
    Calls physically linked mutations in BAM_FILE using coVar
    (https://github.com/andersen-lab/covar)
    """
    locDir = os.path.abspath(os.path.join(os.path.realpath(__file__),
                             os.pardir))
    if reference == 'data/NC_045512_Hu-1.fasta':
        reference = os.path.join(locDir, reference)

    if annot == 'data/NC_045512_Hu-1.gff':
        annot = os.path.join(locDir, annot)

    cmd = [
        'covar',
        '-i', input_bam,
        '-r', reference,
        '-a', annot,
        '-o', output,
        '--start_site', str(start_site),
        '--min_quality', str(min_quality),
        '--min_depth', str(min_depth),
        '--threads', str(threads)
    ]

    # Only add max-site if specified
    if end_site is not None:
        cmd.extend(['--end_site', str(end_site)])

    sys.stdout.flush()  # force python to flush
    completed = subprocess.run(cmd, stdout=subprocess.PIPE)
    sys.exit(completed.returncode)


@cli.command()
@click.argument('covariants',
                type=click.Path(exists=True))
@click.option('--output',
              default='covariants_plot.pdf', show_default=True)
@click.option('--num_clusters', default=10,
              help='number of clusters to plot (sorted by frequency)',
              show_default=True)
@click.option('--min_mutations', default=2,
              help='minimum number of mutations in a cluster to be plotted',
              show_default=True)
@click.option('--nt_muts', is_flag=True,
              help='if included, include nucleotide mutations in x-labels',
              show_default=True)
def plot_covariants(covariants, output, num_clusters,
                    min_mutations, nt_muts):
    """Plot COVARIANTS output as a heatmap"""
    from freyja.read_analysis_tools import plot_covariants as _plot_covariants
    _plot_covariants(covariants, output, num_clusters,
                     min_mutations, nt_muts)


@cli.command()
@click.option(
    '--primer',
    help=(
        'Primer bed file used for amplicon sequencing. Primer name format '
        'example: SARS-CoV-2_1_RIGHT. Primer sequence must be included in '
        'the bed file.'
    ),
)
@click.option(
    '--output_plot',
    default="amplicon_dropout_plot.png",
    help="Output name for the amplicon dropout plots",
)
@click.option(
    '--output_csv',
    default="amplicon_dropout.csv",
    help="Output name for the amplicon dropout CSV file",
)
@click.option(
    '--input_depth',
    help='Depths file of reads aligned to the reference',
)
@click.option(
    '--min_depth',
    default=5,
    help='Minimum coverage depth to define amplicon dropout',
    show_default=True,
)
def ampliconstat(input_depth, primer, min_depth, output_plot, output_csv):
    """
    Provides a summary of amplicon dropouts based on the provided primer file.
    """
    from freyja.utils import (
        process_bed_file,
        check_amplicon_coverage,
        plot_amplicon_depth,
    )

    processed_primers = process_bed_file(primer)
    depth_df = pd.read_csv(
        input_depth,
        sep='\t',
        header=None,
        names=['chromosome', 'position', 'ref_base', 'depth'],
    )

    print("Processing depth file...")
    unaggregated_df, aggregated_df = check_amplicon_coverage(
        depth_df, processed_primers, min_depth
    )

    print("Creating amplicon dropout plot...")
    plot_amplicon_depth(unaggregated_df, output_plot)

    print("Writing amplicon dropout CSV file...")
    aggregated_df.to_csv(output_csv, index=False)


@cli.command()
@click.option('--barcodes', default='',
              help='Path to custom barcode file')
@click.option('--region_start', default=None, type=int,
              help='start position of the covered region')
@click.option('--region_end', default=None, type=int,
              help='end position of the covered region')
@click.option('--regions', default='',
              help='JSON file containing multiple covered regions'
                   ' (same format as --region_of_interest), for use'
                   ' instead of --region_start/--region_end')
@click.option('--output', default='aliased_groups.yml',
              help='Output file prefix',
              type=click.Path(exists=False), show_default=True)
@click.option('--confirmedonly', is_flag=True,
              help="exclude unconfirmed lineages",
              default=False, show_default=True)
@click.option('--lineageyml', default='',
              help='lineage hierarchy file in a yaml format')
@click.option('--relaxedmrca', is_flag=True, default=False,
              help='clusters are assigned robust mrca to handle outliers',
              show_default=True)
@click.option('--relaxedthresh', default=0.9,
              help='associated threshold for robust mrca function',
              show_default=True)
@click.option('--pathogen', type=click.Choice(pathogens),
              default='SARS-CoV-2',
              help='Pathogen of interest.' +
              ' Not used if using --barcodes option.',
              show_default=True)
def cov_res(barcodes, region_start, region_end, regions,
            output, confirmedonly, lineageyml, relaxedmrca,
            relaxedthresh, pathogen):
    """
    Determine which lineages are indistinguishable from one another
    if only a given genomic region (or set of regions) is covered,
    using the same MRCA-collapsing logic as demix --depthcutoff.
    """
    from freyja.utils import (collapse_barcodes,
                              load_barcodes,
                              validate_lineage_parents)
    altname = '' if pathogen == 'SARS-CoV-2' else \
              pathogen_config[pathogen][0]['name']
    if pathogen != 'SARS-CoV-2' and pathogen != '':
        barcode_url = pathogen_config[pathogen][0]['barcodes']
        parts = barcode_url.split("/")
        output_format = parts[10].split(".")[1]
    else:
        output_format = 'feather'
    df_barcodes = load_barcodes(barcodes, pathogen,
                                altname, output_format)

    if isinstance(df_barcodes, bool):
        print('Barcode not available, please download with freyja update')
        sys.exit()

    if confirmedonly:
        confirmed = [dfi for dfi in df_barcodes.index
                     if 'proposed' not in dfi and 'misc' not in dfi]
        df_barcodes = df_barcodes.loc[confirmed, :]

    # drop intra-lineage diversity naming (keeps separate barcodes)
    indexSimplified = [dfi.split('_')[0] for dfi in df_barcodes.index]
    df_barcodes = df_barcodes.loc[indexSimplified, :]

    if region_start is not None and region_end is not None:
        covered = [(min(region_start, region_end),
                   max(region_start, region_end))]
    elif regions != '':
        roi_df = pd.read_json(regions, orient='index')
        covered = list(zip(roi_df['start'].astype(int),
                           roi_df['end'].astype(int)))
        covered = [(min(s, e), max(s, e)) for s, e in covered]
    else:
        raise click.UsageError('Must specify either --region_start/'
                               '--region_end or --regions')

    if lineageyml == '':
        print(f"Using default lineage hierarchy yml for {pathogen}")
        if pathogen == 'SARS-CoV-2':
            lineageyml = os.path.join(locDir, 'data/lineages.yml')
        else:
            try:
                lineageyml = os.path.join(locDir,
                                          f'data/{altname}_lineages.yml')
            except FileNotFoundError as e:
                e.strerror = f'No lineage yml for {pathogen} found. ' + \
                    'It may need to be developed if ' + \
                    'not already present on freyja-barcodes.'
                raise e
    validate_lineage_parents(lineageyml)

    # build a synthetic depth profile: covered sites are treated as
    # fully covered, everything else as uncovered
    sites = sorted({int(mut[1:-1]) for mut in df_barcodes.columns})
    depth = [1 if any(start <= site <= end for start, end in covered)
             else 0 for site in sites]
    df_depth = pd.DataFrame({3: depth}, index=sites)

    collapse_barcodes(df_barcodes, df_depth, 1, lineageyml, locDir,
                      output, relaxedmrca, relaxedthresh, altname, pathogen)


@cli.command()
@click.argument('covariants', type=click.Path(exists=True))
@click.option('--barcodes', default='',
              help='Path to custom barcode file')
@click.option('--groups', default='',
              type=click.Path(exists=False),
              help='lineage groups yaml (name/members entries, as in '
                   'plot_config.yml); if given, also report abundances '
                   'per group')
@click.option('--assign_by', default='majority',
              type=click.Choice(['mrca', 'majority']),
              help='with --groups, assign a cluster to the group of the '
                   'MRCA of its lineages, or to the group holding most of '
                   'its lineages', show_default=True)
@click.option('--max_missing', default=1, type=int,
              help='allow up to this many of a lineage\'s mutations in the '
                   'cluster\'s span to be absent from the cluster',
              show_default=True)
@click.option('--max_extra', default=0, type=int,
              help='allow up to this many of a cluster\'s mutations to be '
                   'absent from the lineage barcode',
              show_default=True)
@click.option('--unassigned', default='other',
              type=click.Choice(['other', 'drop']),
              help='clusters matching no lineage: count them as Other, or '
                   'drop them and renormalise over the assigned clusters',
              show_default=True)
@click.option('--demix_output', is_flag=True, default=False,
              help='also write a freyja demix style output file',
              show_default=True)
@click.option('--meta', default='',
              help='custom lineage to variant metadata file')
@click.option('--ref', default=None,
              help='Reference file in fasta format, for the genome length '
                   '(default for SARS-CoV-2: data/NC_045512_Hu-1.fasta)')
@click.option('--output', default='covariants_assigned',
              help='Output file prefix',
              type=click.Path(exists=False), show_default=True)
@click.option('--confirmedonly', is_flag=True,
              help="exclude unconfirmed lineages",
              default=False, show_default=True)
@click.option('--lineageyml', default='',
              help='lineage hierarchy file in a yaml format')
@click.option('--relaxedmrca', is_flag=True, default=False,
              help='clusters are assigned robust mrca to handle outliers',
              show_default=True)
@click.option('--relaxedthresh', default=0.9,
              help='associated threshold for robust mrca function',
              show_default=True)
@click.option('--pathogen', type=click.Choice(pathogens),
              default='SARS-CoV-2',
              help='Pathogen of interest.' +
              ' Not used if using --barcodes option.',
              show_default=True)
def covariants_assign(covariants, barcodes, groups, assign_by, max_missing,
                      max_extra, unassigned, demix_output, meta, ref, output,
                      confirmedonly, lineageyml, relaxedmrca, relaxedthresh,
                      pathogen):
    """
    Assign the read-level clusters in a COVARIANTS file (from
    freyja covariants) to the lineages they cannot be told apart from.
    Each cluster is matched against the barcodes over the span its reads
    cover, and labelled with the MRCA of the matching lineages (using the
    same MRCA logic as demix --depthcutoff).
    """
    from freyja.sample_deconv import buildLineageMap, map_to_constellation
    from freyja.utils import (assign_covariants_to_lineages,
                              class_to_group,
                              get_barcode_version,
                              get_pathogen_label,
                              load_barcodes,
                              load_lineage_groups,
                              read_lineage_file,
                              span_coverage,
                              sum_cluster_abundances,
                              validate_lineage_parents)
    altname = '' if pathogen == 'SARS-CoV-2' else \
              pathogen_config[pathogen][0]['name']
    if pathogen != 'SARS-CoV-2' and pathogen != '':
        barcode_url = pathogen_config[pathogen][0]['barcodes']
        parts = barcode_url.split("/")
        output_format = parts[10].split(".")[1]
    else:
        output_format = 'feather'
    df_barcodes = load_barcodes(barcodes, pathogen,
                                altname, output_format)

    if isinstance(df_barcodes, bool):
        print('Barcode not available, please download with freyja update')
        sys.exit()

    if confirmedonly:
        confirmed = [dfi for dfi in df_barcodes.index
                     if 'proposed' not in dfi and 'misc' not in dfi]
        df_barcodes = df_barcodes.loc[confirmed, :]

    # drop intra-lineage diversity naming (keeps separate barcodes)
    indexSimplified = [dfi.split('_')[0] for dfi in df_barcodes.index]
    df_barcodes = df_barcodes.loc[indexSimplified, :]

    if lineageyml == '':
        print(f"Using default lineage hierarchy yml for {pathogen}")
        if pathogen == 'SARS-CoV-2':
            lineageyml = os.path.join(locDir, 'data/lineages.yml')
        else:
            try:
                lineageyml = os.path.join(locDir,
                                          f'data/{altname}_lineages.yml')
            except FileNotFoundError as e:
                e.strerror = f'No lineage yml for {pathogen} found. ' + \
                    'It may need to be developed if ' + \
                    'not already present on freyja-barcodes.'
                raise e
    validate_lineage_parents(lineageyml)

    df_covariants = pd.read_csv(covariants, sep='\t')
    lineage_data = {lin['name']: lin for lin in
                    read_lineage_file(lineageyml, locDir, pathogen,
                                      fileOnly=True)}
    assigned = assign_covariants_to_lineages(
        df_covariants, df_barcodes, lineage_data, max_missing, max_extra,
        relaxedmrca, relaxedthresh)

    # label -> every lineage of any cluster given that label
    collapsed = {}
    for label, lins in zip(assigned['assigned_classes'],
                           assigned['lineages']):
        if label != 'unassigned':
            collapsed.setdefault(label, set()).update(lins.split(';'))
    collapsed = {label: sorted(lins) for label, lins in collapsed.items()}
    with open(f'{output}_collapsed_lineages.yml', 'w') as f:
        yaml.dump(collapsed, f, default_flow_style=False)
    print(f'class lineages saved to {output}_collapsed_lineages.yml')

    if groups != '':
        # group of each cluster, from the lineages assigned to it
        patterns = load_lineage_groups(groups, lineage_data)
        alias = {name: lin['alias'] for name, lin in lineage_data.items()}
        assigned['assigned_groups'] = [
            class_to_group(cls, lins.split(';'), patterns, alias, assign_by)
            if cls != 'unassigned' else 'unassigned'
            for cls, lins in zip(assigned['assigned_classes'],
                                 assigned['lineages'])]
    assigned.to_csv(f'{output}_clusters.tsv', sep='\t', index=False)

    # abundance per class (and per group); unassigned clusters count as
    # Other or are dropped (--unassigned)
    abundance, unassigned_freq = sum_cluster_abundances(
        assigned, 'assigned_classes', unassigned)
    abundance.rename_axis('lineage_class') \
        .to_csv(f'{output}_abundances.tsv', sep='\t')
    print(f'cluster assignments saved to {output}_clusters.tsv\n'
          f'class abundances saved to {output}_abundances.tsv\n'
          f'unassigned cluster frequency: {unassigned_freq:.4f}')

    if demix_output:
        # coverage is the percent of the genome spanned by the clusters
        lineages = list(abundance.index)
        if ref is None and pathogen == 'SARS-CoV-2':
            ref = os.path.join(locDir, 'data/NC_045512_Hu-1.fasta')
        coverage = float('nan')
        if ref is not None:
            with open(ref) as f:
                genome_length = sum(len(line.strip()) for line in f
                                    if not line.startswith('>'))
            coverage = span_coverage(assigned['coverage_start'],
                                     assigned['coverage_end'], genome_length)
        demix_df = pd.Series(
            data=(map_to_constellation(lineages, abundance.values,
                                       buildLineageMap(meta)),
                  ' '.join(lineages),
                  ' '.join(['%.8f' % ab for ab in abundance.values]),
                  float('nan'), coverage,
                  get_pathogen_label(barcodes, pathogen),
                  get_barcode_version(barcodes, pathogen, altname),
                  __version__),
            index=['summarized', 'lineages', 'abundances', 'resid',
                   'coverage', 'pathogen', 'barcode_version',
                   'freyja_version'],
            name=covariants)
        demix_df.to_csv(f'{output}_demix.tsv', sep='\t')
        print(f'demix style output saved to {output}_demix.tsv')

    if groups != '':
        group_abundance, _ = sum_cluster_abundances(
            assigned, 'assigned_groups', unassigned)
        group_abundance.rename_axis('lineage_group') \
            .to_csv(f'{output}_group_abundances.tsv', sep='\t')
        print(f'group abundances ({assign_by}) saved to '
              f'{output}_group_abundances.tsv')


if __name__ == '__main__':
    cli()
