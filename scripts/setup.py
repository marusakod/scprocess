# functions for setting up scprocess_data


import argparse
import json
import tempfile
import urllib.request
import pathlib
import gzip
import os
import re
import subprocess
import yaml
import tarfile
import shutil
import gzip
import polars as pl

TENX_NAMES    = ['human_2020', 'human_2024', 'mouse_2020', 'mouse_2024']
TENX_MITOS    = {
  'human_2020': "^MT-", 
  'human_2024': "^MT-",
  'mouse_2020': "^mt-", 
  'mouse_2024': "^mt-"
}
URLS_10X_REFS = {
  'human_2020': "https://cf.10xgenomics.com/supp/cell-exp/refdata-gex-GRCh38-2020-A.tar.gz", 
  'human_2024': "https://cf.10xgenomics.com/supp/cell-exp/refdata-gex-GRCh38-2024-A.tar.gz", 
  'mouse_2020': "https://cf.10xgenomics.com/supp/cell-exp/refdata-gex-mm10-2020-A.tar.gz", 
  'mouse_2024': "https://cf.10xgenomics.com/supp/cell-exp/refdata-gex-GRCm39-2024-A.tar.gz"
}
URLS_GTF_TXTS = { 
  'human_2020': "https://zenodo.org/records/24904868/files/human_2020_rrna_genes_gtf.txt.gz",
  'human_2024': "https://zenodo.org/records/24904868/files/human_2024_rrna_genes_gtf.txt.gz",
  'mouse_2020': "https://zenodo.org/records/24904868/files/mouse_2020_rrna_genes_gtf.txt.gz",
  'mouse_2024': "https://zenodo.org/records/24904868/files/mouse_2024_rrna_genes_gtf.txt.gz"
}
URLS_ZEN_IDXS = { 
  'human_2020': "https://zenodo.org/records/24904868/files/alevin-idx_human_2020_rrna.tar.gz",
  'human_2024': "https://zenodo.org/records/24904868/files/alevin-idx_human_2024_rrna.tar.gz",
  'mouse_2020': "https://zenodo.org/records/24904868/files/alevin-idx_mouse_2020_rrna.tar.gz",
  'mouse_2024': "https://zenodo.org/records/24904868/files/alevin-idx_mouse_2024_rrna.tar.gz"
}

TENX_PROBE_SET_NAMES = ['human_v1', 'mouse_v1', 'human_v2', 'mouse_v2']

# annotation source (a key of URLS_GTF_TXTS) that gene_type / coordinates are taken from
TENX_PROBE_SET_ANNOTS = {
  'human_v1': "human_2024",
  'human_v2': "human_2024",
  'mouse_v1': "mouse_2024",
  'mouse_v2': "mouse_2024"
}

# flex chemistry each 10x probe set was designed for
TENX_PROBE_SET_CHEMS = {
  'human_v1': "flexv1",
  'mouse_v1': "flexv1",
  'human_v2': "flexv2",
  'mouse_v2': "flexv2"
}

TENX_PROBE_SET_MITOS = {
  'human_v1': "^MT-",
  'human_v2': "^MT-",
  'mouse_v1': "^mt-",
  'mouse_v2': "^mt-"
}

# placeholder annotation for probes that have no entry in the reference GTF
CUSTOM_PROBE_GENE_TYPE  = "custom_probe"
CUSTOM_PROBE_CHROMOSOME = "custom"
UNKNOWN_GENE_TYPE       = "unknown"
UNKNOWN_CHROMOSOME      = "unknown"

# gene ids containing this came from an Ensembl annotation rather than a custom probe.
# unanchored, because 10x prefixes retired genes with DEPRECATED_
ENSEMBL_GENE_RE = re.compile(r'ENS[A-Z]*G\d+')

URLS_10X_PROBE_SETS = {
  'human_v1': "https://cf.10xgenomics.com/supp/cell-exp/probeset/Chromium_Human_Transcriptome_Probe_Set_v1.1.0_GRCh38-2024-A.csv",
  'mouse_v1': "https://cf.10xgenomics.com/supp/cell-exp/probeset/Chromium_Mouse_Transcriptome_Probe_Set_v1.1.1_GRCm39-2024-A.csv",
  'human_v2': "https://cf.10xgenomics.com/supp/cell-exp/probeset/Chromium_Human_Transcriptome_Probe_Set_v2.0.0_GRCh38-2024-A.csv",
  'mouse_v2': "https://cf.10xgenomics.com/supp/cell-exp/probeset/Chromium_Mouse_Transcriptome_Probe_Set_v2.0.0_GRCm39-2024-A.csv"
}

URLS_10X_PROBE_BCS = {
  'flexv1': "https://cf.10xgenomics.com/supp/cell-exp/probeset/probe-barcodes-fixed-rna-profiling.txt",
  'flexv2': "https://cf.10xgenomics.com/supp/cell-exp/probeset/flex-v2-384.txt"
}

from train_xgboost import builtin_models

URLS_XGBOOSTS = {name: model['url'] for name, model in builtin_models().items()}

CELLRANGER_RESOURCE_FILES = (
  'cellranger_gex_barcode_whitelist_3v2_5v1_5v2.txt',
  'cellranger_gex_barcode_whitelist_3v3.txt',
  'cellranger_gex_barcode_whitelist_3v4.txt',
  'cellranger_gex_barcode_whitelist_5v3.txt',
  'cellranger_gex_barcode_whitelist_multiome_gex.txt',
  'cellranger_gex_barcode_whitelist_flexv1.txt',
  'cellranger_gex_barcode_whitelist_flexv2.txt',
  'cellranger_hto_barcode_whitelist_3v3.txt',
  'cellranger_hto_barcode_whitelist_3v4.txt',
  'cellranger_whitelist_translation_3v3.txt',
  'cellranger_whitelist_translation_3v4.txt',
  'cellranger_probe_barcodes_flexv1.tsv',
  'cellranger_probe_barcodes_flexv2.tsv',
  'ocm_overhang_map.txt',
  'cellranger_whitelists.csv',
  '.cellranger_version',
)

SCPROCESS_SUPPORT_MANIFEST_F = pathlib.Path(__file__).resolve().parents[1] / 'resources/scprocess_data.json'

COMPLEMENT = str.maketrans('ACGT', 'TGCA')

def _reverse_complement(seq):
  return seq.translate(COMPLEMENT)[::-1]


def get_scprocess_data(scdata_dir):
  manifest = json.loads(SCPROCESS_SUPPORT_MANIFEST_F.read_text())
  expected_files = set(manifest['files'])
  scdata_dir = pathlib.Path(scdata_dir)
  scdata_dir.mkdir(parents = True, exist_ok = True)
  print('Downloading scprocess marker tables and gene sets from Zenodo')

  # Check the archive members before replacing installed data.
  with tempfile.TemporaryDirectory(dir = scdata_dir) as temporary_dir:
    staging_dir = pathlib.Path(temporary_dir)
    download_f = staging_dir / 'support.tar.gz'
    urllib.request.urlretrieve(manifest['url'], download_f)

    expected_directories = {str(parent)
      for filename in expected_files
      for parent in pathlib.PurePosixPath(filename).parents if str(parent) != '.'}
    found_files = set()
    with tarfile.open(download_f, 'r:gz') as archive:
      for member in archive.getmembers():
        member_path = pathlib.PurePosixPath(member.name)
        if member.isdir() and member.name in expected_directories:
          continue
        is_expected_file = (
          member.isfile() and not member_path.is_absolute()
          and '..' not in member_path.parts and member.name in expected_files
          and member.name not in found_files)
        if not is_expected_file:
          raise ValueError(f'Unexpected support archive member: {member.name}')

        staged_f = staging_dir / member.name
        staged_f.parent.mkdir(parents = True, exist_ok = True)
        with archive.extractfile(member) as source, staged_f.open('wb') as dest:
          shutil.copyfileobj(source, dest)
        found_files.add(member.name)
    if found_files != expected_files:
      raise ValueError('Incomplete support archive')

    # Replace only the named support files; custom models and other data remain.
    for filename in sorted(found_files):
      destination = scdata_dir / filename
      destination.parent.mkdir(parents = True, exist_ok = True)
      shutil.copy2(staging_dir / filename, destination)
  print('Installed scprocess support data')


def get_cellranger_data(scdata_dir, ranger_url, whitelists_lu_f, ranger_version_f):
  # Complete installed vendor files can be reused when only Zenodo data changes.
  ranger_data_dir = pathlib.Path(scdata_dir) / 'cellranger_ref'
  complete = all((ranger_data_dir / name).is_file() for name in CELLRANGER_RESOURCE_FILES)
  version_f = pathlib.Path(ranger_version_f)
  if not ranger_url:
    if complete:
      print('Reusing installed Cell Ranger resources')
      return
    raise ValueError('Provide a valid Cell Ranger download link for first-time setup')

  version_match = re.search(r"cellranger-(\d+\.\d+\.\d+)", ranger_url)
  if version_match is None:
    raise ValueError('Provide a valid Cell Ranger download link for first-time setup')
  ranger_version = version_match.group(1)
  if complete and version_f.read_text().strip() == ranger_version:
    print('Reusing installed Cell Ranger resources')
    return
  extract_cellranger_resources(str(ranger_data_dir), whitelists_lu_f, ranger_url, ranger_version)
  version_f.write_text(ranger_version)


def extract_cellranger_resources(output_dir, whitelists_lu_f, ranger_url, ranger_version):

  os.makedirs(output_dir, exist_ok=True)

  tmp_tar    = f"cellranger-{ranger_version}.tar.gz"
  tar_path   = os.path.join(output_dir, tmp_tar)

  # download cellranger
  print(f"Downloading CellRanger")
  subprocess.run(["wget", "-O", tar_path, ranger_url])
  
   # whitelist names in cellranger and new names for scprocess
  cr_wls_dict = {
    "3v2_5v1_5v2": "737K-august-2016.txt",          
    "3v3": "3M-february-2018_TRU.txt.gz",          
    "3v4": "3M-3pgex-may-2023_TRU.txt.gz",         
    "5v3": "3M-5pgex-jan-2023.txt.gz",          
    "multiome": "737K-arc-v1.txt.gz",
    "flexv1": "737K-fixed-rna-profiling.txt.gz", 
    "flexv2": "737K-flex-v2.txt.gz"            
  }

  sc_gex_wl_dict = {
    "3v2_5v1_5v2": "cellranger_gex_barcode_whitelist_3v2_5v1_5v2.txt", 
    "3v3": "cellranger_gex_barcode_whitelist_3v3.txt", 
    "3v4": "cellranger_gex_barcode_whitelist_3v4.txt", 
    "5v3": "cellranger_gex_barcode_whitelist_5v3.txt", 
    "multiome": "cellranger_gex_barcode_whitelist_multiome_gex.txt",
    "flexv1": "cellranger_gex_barcode_whitelist_flexv1.txt",
    "flexv2": "cellranger_gex_barcode_whitelist_flexv2.txt"
  }

  translation_cr_wl_dict = {
    "3v3": "3M-february-2018_NXT.txt.gz",          
    "3v4": "3M-3pgex-may-2023_NXT.txt.gz",         
  }

  translation_sc_wl_dict = {
    "3v3": "cellranger_whitelist_translation_3v3.txt",
    "3v4": "cellranger_whitelist_translation_3v4.txt",
  }

  sc_hto_wl_dict = {
    "3v3": "cellranger_hto_barcode_whitelist_3v3.txt",
    "3v4": "cellranger_hto_barcode_whitelist_3v4.txt",
  }
  

  print("Extracting whitelists from CellRanger")
  # extract gex whitelist and translation files from cellranger and rename them
  _extract_whitelists(tar_path, cr_wls_dict, sc_gex_wl_dict, output_dir, is_translation=False)
  _extract_whitelists(tar_path, translation_cr_wl_dict, translation_sc_wl_dict, output_dir, is_translation=True)

  # extract hto whitelists from translation files (the first column of barcodes in the translation file corresponds to hto barcodes)
  print("Extracting hto whitelists")
  _get_hto_wl_from_translation(sc_hto_wl_dict, translation_sc_wl_dict, output_dir)

  # extract OCM overhang map from cellranger
  print("Extracting OCM overhang map")
  _extract_whitelists(tar_path,
    {"overhang": "overhang.txt"},
    {"overhang": "ocm_overhang_map.txt"},
    output_dir, is_translation=True)

  # create a lookup table for all whitelists
  chem_lu_dict = {
    "3v2_5v1_5v2": ["3v2", "5v1", "5v2"],
    "3v3": ["3v3"],
    "3v4": ["3v4"],
    "5v3": ["5v3"],
    "multiome": ["multiome"],
    "flexv1": ["flexv1"],
    "flexv2": ["flexv2"]
    }

  chem_ord = ["3v2", "3v3", "3v4", "5v1", "5v2", "5v3", "multiome", "flexv1", "flexv2"]
    
  chem_rows = []
  reverse_map = {label: dict_key for dict_key, labels in chem_lu_dict.items() for label in labels}

  for chem in chem_ord:
    dict_key = reverse_map[chem]
    chem_rows.append({
     "chemistry": chem,
     "gex_barcodes_f": sc_gex_wl_dict.get(dict_key, ""),
     "hto_barcodes_f": sc_hto_wl_dict.get(dict_key, ""),
     "translation_f": translation_sc_wl_dict.get(dict_key, "")
    })

  chem_df = pl.from_dicts(chem_rows)
  chem_df.write_csv(whitelists_lu_f)

  # download proba barcodes and make lookup table
  print("Downloading probe barcodes")
  flex_ls = ["flexv1", "flexv2"]
  for flex in flex_ls:
    url      = URLS_10X_PROBE_BCS[flex]
    output_f = os.path.join(output_dir, f"cellranger_probe_barcodes_{flex}.txt")
    subprocess.run(["wget", "-O", output_f, url])
    # convert to tsv
    with open(output_f, 'r') as f:
      content = f.read().replace(',', '\t')

    # NOTE: pre-simpleaf 0.25, flexv2 barcodes were RC'd here (see issue #192).
    # With simpleaf >=0.25, the chemistry preset handles orientation via sample_bc_ori,
    # so barcodes are stored in their original (forward) orientation.

    with open(os.path.join(output_dir, f"cellranger_probe_barcodes_{flex}.tsv"), 'w') as f:
      f.write(content)
  
  # cleanup
  print("Cleaning up")
  os.remove(output_f)
  os.remove(tar_path)
  
  return
  

def _extract_whitelists(tar_path, cr_wls_dict, sc_wl_dict, output_dir, is_translation = False): 
  # extract whitelist files from cellranger and rename them
  with tarfile.open(tar_path, "r:gz") as tar:
    for member in tar.getmembers():
      full_path = member.name
      filename  = os.path.basename(full_path)

      is_in_translation_dir = "barcodes/translation/" in full_path
      if is_translation != is_in_translation_dir:
        continue

      if "lib/python/cellranger/barcodes/" in full_path:
        for key, cr_name in cr_wls_dict.items():
          if filename == cr_name and key in sc_wl_dict:
            sc_name     = sc_wl_dict[key]
            final_path  = os.path.join(output_dir, sc_name)
                  
            f_extracted = tar.extractfile(member)
            if f_extracted:
              if filename.endswith(".gz"):
                with gzip.GzipFile(fileobj=f_extracted) as gz:
                    with open(final_path, 'wb') as f_out:
                      shutil.copyfileobj(gz, f_out)
                        
              else:
                with open(final_path, 'wb') as f_out:
                  shutil.copyfileobj(f_extracted, f_out)

  return


def _get_hto_wl_from_translation(sc_hto_wl_dict, translation_sc_wl_dict, output_dir): 
  for chem in sc_hto_wl_dict.keys(): # Changed .key to .keys()
    translation_f = os.path.join(output_dir, translation_sc_wl_dict[chem])
    hto_wl_f      = os.path.join(output_dir, sc_hto_wl_dict[chem])
    
    translation_df = pl.read_csv(translation_f, has_header=False, separator= '\t')

    translation_df.select(translation_df.columns[0]).write_csv(
      hto_wl_f, include_header=False
      )

  return


def get_txome_index_parameters(config):
  # initialize
  ref_txomes  = config.get('ref_txomes', {})
  SETUP_LS    = []

  # get parameters for all specified tenx genomes
  if 'tenx' in ref_txomes:
    # get just tenx list
    tenx_ls     = ref_txomes['tenx']
    for spec_tenx in tenx_ls:
      SETUP_LS.append(_get_index_parameters_tenx(spec_tenx, TENX_NAMES))

  # get parameters for all specified custom genomes
  if 'custom' in ref_txomes:
    # get just custom list
    custom_ls     = ref_txomes['custom']
    for spec_custom in custom_ls:
      SETUP_LS.append(_get_index_parameters_custom(spec_custom))

  # check no duplicate names
  setup_names = [ s['name'] for s in SETUP_LS ]
  if not len(setup_names) == len(set(setup_names)):
    raise KeyError("Duplicated genome names are not allowed!")

  # check if reference for tutorial needs to be added
  if 'mouse_2024' not in setup_names:
    spec_tmp    = {'name': "mouse_2024"}
    setup_names.append('mouse_2024')
    SETUP_LS.append( _get_index_parameters_tenx(spec_tmp, TENX_NAMES) )

  # make dictionary instead
  SETUP_LS    = dict(zip(setup_names, SETUP_LS))

  return SETUP_LS


def _get_index_parameters_tenx(spec_tenx, TENX_NAMES):

  if spec_tenx['name'] not in TENX_NAMES:
    raise ValueError(f"name of tenx reference transcriptome {spec_tenx['name']} is incorrect")
  
  # define defaults
  spec_tenx["gtf"]          = None
  spec_tenx["fasta"]        = None
  spec_tenx["mito_str"]     = TENX_MITOS[ spec_tenx['name'] ]
  spec_tenx["is_tenx"]      = True
  if not "decoys" in spec_tenx:
    spec_tenx["decoys"]       = True
  if not "rrnas" in spec_tenx:
    spec_tenx["rrnas"]        = True
  spec_tenx['is_prebuilt']  = spec_tenx['decoys'] and spec_tenx['rrnas']

  return spec_tenx


def _get_index_parameters_custom(spec_custom):
  # check if all required entries are specified
  if not os.path.isfile(spec_custom['gtf']):
    raise FileNotFoundError(f"file {spec_custom['gtf']} specified in configfile doesn't exist")
  if not os.path.isfile(spec_custom['fasta']):
    raise FileNotFoundError(f"file {spec_custom['fasta']} specified in configfile doesn't exist")

  # fill in defaults if we need to
  if not "decoys" in spec_custom:
    spec_custom["decoys"]     = True
  if not "rrnas" in spec_custom:
    spec_custom["rrnas"]      = True

  return spec_custom


def get_probe_set_parameters(config):
  probe_sets  = config.get('probe_sets', {})
  SETUP_LS    = []

  if 'tenx' in probe_sets:
    tenx_ls   = probe_sets['tenx']
    for spec_tenx in tenx_ls:
      SETUP_LS.append(_get_probe_set_parameters_tenx(spec_tenx))

  if 'custom' in probe_sets:
    custom_ls = probe_sets['custom']
    for spec_custom in custom_ls:
      SETUP_LS.append(_get_probe_set_parameters_custom(spec_custom))

  # check no duplicate names
  setup_names = [s['name'] for s in SETUP_LS]
  if not len(setup_names) == len(set(setup_names)):
    raise KeyError("Duplicated probe set names are not allowed!")

  SETUP_LS    = dict(zip(setup_names, SETUP_LS))

  return SETUP_LS


def _get_probe_set_parameters_tenx(spec_tenx):
  if spec_tenx['name'] not in TENX_PROBE_SET_NAMES:
    raise ValueError(f"Probe set name '{spec_tenx['name']}' is not valid. "
      f"Choose from: {TENX_PROBE_SET_NAMES}")

  spec_tenx['probe_csv']    = None
  spec_tenx['mito_str']     = TENX_PROBE_SET_MITOS[spec_tenx['name']]
  spec_tenx['chemistry']    = TENX_PROBE_SET_CHEMS[spec_tenx['name']]
  spec_tenx['annotation']   = TENX_PROBE_SET_ANNOTS[spec_tenx['name']]
  spec_tenx['is_tenx']      = True
  spec_tenx['is_probe_set'] = True

  return spec_tenx


def _get_probe_set_parameters_custom(spec_custom):
  # custom probe sets are supplied as a local 10x-format probe set CSV rather than
  # downloaded, so there is no name to infer chemistry / annotation from
  if not os.path.isfile(spec_custom['probe_csv']):
    raise FileNotFoundError(f"probe_csv {spec_custom['probe_csv']} specified in configfile doesn't exist")
  if spec_custom['annotation'] not in URLS_GTF_TXTS:
    raise ValueError(f"annotation '{spec_custom['annotation']}' is not valid. "
      f"Choose from: {list(URLS_GTF_TXTS)}")

  # mito string can be derived from the annotation if not given
  if not "mito_str" in spec_custom:
    spec_custom['mito_str']   = TENX_MITOS[spec_custom['annotation']]
  spec_custom['is_tenx']      = False
  spec_custom['is_probe_set'] = True

  return spec_custom


def _safe_boolean(val):
  if type(val) is bool:
    res = val
  elif val in ["True", "true"]:
    res = True
  elif val in ["False", "false"]:
    res = False
  else:
    raise ValueError('{val} is not a boolean')

  return res


# function that makes simpleaf index
def set_up_txome_index(scdata_dir, txome_name, fasta_f, gtf_f, index_dir, mito_str, is_prebuilt, is_tenx, has_decoy, has_rrna, n_cores):

  # create output directories
  ref_dir   = os.path.join(scdata_dir, 'reference_transcriptomes', txome_name)
  idx_dir   = os.path.join(scdata_dir, 'alevin_fry_home', 'ref_txomes', txome_name)
  os.makedirs(ref_dir,  exist_ok=True)
  os.makedirs(idx_dir,  exist_ok=True)
  gtf_txt_f = os.path.join(ref_dir, f'{txome_name}_genes_gtf.txt.gz')

  # if prebuilt, just download index
  if is_prebuilt:
    _download_prebuilt_index(txome_name, idx_dir)
    _download_gtf_txt_file(txome_name, ref_dir, gtf_txt_f)
  else:
    if is_tenx:
      if has_rrna == True:
        fasta_f, gtf_f  = _make_10x_fasta_and_gtf_w_rrna(ref_dir, txome_name)
      else:
        fasta_f, gtf_f  = _download_predefined_fasta_and_gtf(ref_dir, txome_name)
    else:
      # copy custom files
      fasta_f, gtf_f  = _copy_custom_fasta_and_gtf(ref_dir, txome_name, fasta_f, gtf_f)

    # build index
    _build_index_w_simpleaf(txome_name, idx_dir, has_decoy, fasta_f, gtf_f, n_cores = n_cores)

    # save gtf_txt file
    _make_gtf_txt_file(gtf_f, gtf_txt_f)


  # create one dataframe from all dictionaries
  yaml_f    = os.path.join(idx_dir, f"{txome_name}_index_params.yaml")
  _make_index_params_yaml(yaml_f, txome_name, fasta_f, index_dir, gtf_f, gtf_txt_f, mito_str, has_decoy, has_rrna, is_prebuilt, is_tenx)

  print(f'completed making index for {txome_name} genome in {scdata_dir}.')

  return 


def set_up_probe_set_index(scdata_dir, probe_set_name, src_probe_csv, mito_str, chemistry,
    annotation, is_tenx, n_cores):
  # get probe set CSV: 10x panels are downloaded, custom ones are copied in from disk
  probe_csv_dir = os.path.join(scdata_dir, 'probe_sets', probe_set_name)
  os.makedirs(probe_csv_dir, exist_ok=True)

  probe_csv_f   = os.path.join(probe_csv_dir, f'{probe_set_name}_probe_set.csv')

  if is_tenx:
    probe_csv_url = URLS_10X_PROBE_SETS[probe_set_name]
    print(f'Downloading probe set CSV for {probe_set_name}')
    subprocess.run(['wget', '-O', probe_csv_f, probe_csv_url], check=True)
  else:
    if not os.path.isfile(src_probe_csv):
      raise FileNotFoundError(f"probe set CSV '{src_probe_csv}' doesn't exist")
    print(f'Copying custom probe set CSV for {probe_set_name} from {src_probe_csv}')
    shutil.copyfile(src_probe_csv, probe_csv_f)

  # build alevin index from probe set
  idx_dir = os.path.join(scdata_dir, 'alevin_fry_home', 'probe_sets', probe_set_name)
  os.makedirs(idx_dir, exist_ok=True)

  _build_index_from_probe_set(probe_set_name, probe_csv_f, idx_dir, n_cores)

  # create gene info file
  gene_info_f = os.path.join(probe_csv_dir, f'{probe_set_name}_gene_info.txt.gz')
  _make_probe_set_gene_info_file(probe_set_name, probe_csv_f, gene_info_f, annotation)

  # save yaml with parameters
  yaml_f    = os.path.join(idx_dir, f'{probe_set_name}_index_params.yaml')
  _make_probe_set_index_params_yaml(yaml_f, probe_set_name, probe_csv_f, idx_dir, mito_str,
    gene_info_f, chemistry, annotation, is_tenx)

  print(f'Completed making probe set index for {probe_set_name} in {scdata_dir}.')

  return


def _build_index_from_probe_set(probe_set_name, probe_csv_f, idx_dir, n_cores):
  print(f'Building alevin index from probe set {probe_set_name}')

  bash_script = f"""
  #!/bin/bash
  ulimit -n 2048

  # simpleaf configuration
  export ALEVIN_FRY_HOME="/tmp/alevin_fry_home"
  mkdir -p ${{ALEVIN_FRY_HOME}}
  if [ ! -d "${{ALEVIN_FRY_HOME}}" ]; then
    raise error "couldn't create ALEVIN_FRY_HOME directory in /tmp"
  fi
  simpleaf set-paths

  # change working directory to tmp directory
  cd ${{ALEVIN_FRY_HOME}}

  # set up this build
  TMP_IDX_DIR="${{ALEVIN_FRY_HOME}}/{probe_set_name}"

  # simpleaf index from probe set CSV
  simpleaf index \
    --output {idx_dir} \
    --probe-csv {probe_csv_f} \
    --overwrite --threads {n_cores} \
    --work-dir ${{TMP_IDX_DIR}}

  # tidy up
  rm -rf ${{ALEVIN_FRY_HOME}}
  """

  print(bash_script)
  subprocess.run(bash_script, shell=True, executable='/bin/bash', check=True)

  return


def _make_probe_set_index_params_yaml(yaml_f, probe_set_name, probe_csv_f, idx_dir, mito_str,
    gene_info_f, chemistry, annotation, is_tenx):
  param_ls = {
    "reference":    probe_set_name,
    "probe_csv_f":  probe_csv_f,
    "index_dir":    idx_dir,
    "gtf_f":        None,
    "gene_info_f":  gene_info_f,
    "mito_str":     mito_str,
    "chemistry":    chemistry,
    "annotation":   annotation,
    "has_decoy":    False,
    "has_rrna":     False,
    "is_prebuilt":  False,
    "is_tenx":      is_tenx,
    "is_probe_set": True
  }
  with open(yaml_f, 'w') as f:
    yaml.dump(param_ls, f)

  return


def _make_probe_set_gene_info_file(probe_set_name, probe_csv_f, gene_info_f, annotation):
  print(f'Creating gene info file for probe set {probe_set_name}')

  # read probe csv (skip comment lines), get one row per unique gene
  probe_df = pl.read_csv(probe_csv_f, comment_prefix='#')
  gene_df  = probe_df.select(['gene_id', 'gene_name']).unique()

  # genet gene annotations and chromosome info from the relevant gtf txt file
  gtf_txt_url = URLS_GTF_TXTS[annotation]
  print(f'Reading gene annotation from {gtf_txt_url}')
  gtf_txt_df  = pl.read_csv(gtf_txt_url, separator='\t')

  # join probe genes with gtf annotation on ensembl_id
  gene_info_df = (
    gene_df.join(
      gtf_txt_df.select(['ensembl_id', 'gene_type', 'chromosome', 'start', 'end', 'strand', 'width']),
      left_on='gene_id',
      right_on='ensembl_id',
      how='left'
    )
    .rename({'gene_id': 'ensembl_id', 'gene_name': 'symbol'})
  )

  # custom panels can contain probes for transgenes, splice junctions and tags that have no
  # entry in the reference GTF. downstream code requires every probed feature to be present
  # with non-null annotation, so fill the gaps: features whose id contains no Ensembl gene id
  # are flagged as custom probes (making them filterable as a biotype), the rest as unknown.
  # note that 10x panels contain retired genes named DEPRECATED_<ensembl_id>; those are Ensembl
  # genes that have dropped out of the GTF, not custom probes.
  is_custom     = ~pl.col('ensembl_id').str.contains(ENSEMBL_GENE_RE.pattern)
  is_unmatched  = pl.col('gene_type').is_null()
  n_custom      = gene_info_df.filter(is_unmatched & is_custom).height
  n_unknown     = gene_info_df.filter(is_unmatched & ~is_custom).height
  if n_custom > 0:
    print(f'  annotating {n_custom} features not in the GTF as "{CUSTOM_PROBE_GENE_TYPE}"')
  if n_unknown > 0:
    print(f'  annotating {n_unknown} Ensembl genes not in the GTF as "{UNKNOWN_GENE_TYPE}"')

  gene_info_df = (
    gene_info_df
    .with_columns([
      pl.when(is_unmatched)
        .then(pl.when(is_custom).then(pl.lit(CUSTOM_PROBE_GENE_TYPE)).otherwise(pl.lit(UNKNOWN_GENE_TYPE)))
        .otherwise(pl.col('gene_type')).alias('gene_type'),
      pl.when(is_unmatched)
        .then(pl.when(is_custom).then(pl.lit(CUSTOM_PROBE_CHROMOSOME)).otherwise(pl.lit(UNKNOWN_CHROMOSOME)))
        .otherwise(pl.col('chromosome')).alias('chromosome'),
      pl.col('start').fill_null(0),
      pl.col('end').fill_null(0),
      pl.col('strand').fill_null('+'),
      pl.col('width').fill_null(0)
    ])
    # custom features are named with gene_name == gene_id; don't duplicate that into gene_id.
    # Ensembl genes keep symbol_ensembl_id even when unnamed, so 10x panels are unaffected
    .with_columns(
      pl.when(is_custom & (pl.col('symbol') == pl.col('ensembl_id')))
        .then(pl.col('symbol'))
        .otherwise(pl.col('symbol') + '_' + pl.col('ensembl_id')).alias('gene_id')
    )
    .select(['gene_id', 'ensembl_id', 'symbol', 'gene_type', 'chromosome', 'start', 'end', 'strand', 'width'])
  )

  # downstream code (.get_gene_annots) asserts that gene_id is unique
  if gene_info_df['gene_id'].n_unique() < gene_info_df.height:
    dups = (gene_info_df.group_by('gene_id').len()
      .filter(pl.col('len') > 1)['gene_id'].to_list())
    raise ValueError(f"duplicated gene_id values in probe set {probe_set_name}: {', '.join(dups[:10])}")

  # save
  buf = gene_info_df.write_csv(separator='\t').encode()
  with gzip.open(gene_info_f, 'wb') as f:
    f.write(buf)

  return


def _download_prebuilt_index(ref_txome, idx_dir):
  # get index url
  print('Downloading alevin index for ' + ref_txome)
  idx_url   = URLS_ZEN_IDXS[ref_txome]

  # make output directory
  os.chdir(idx_dir)

  # download index
  idx_name  = f'alevin-idx_{ref_txome}_rrna.tar.gz'
  result = subprocess.run(f"wget {idx_url}", shell=True)
  if result.returncode != 0 or not os.path.exists(idx_name):
    raise RuntimeError(f"Failed to download prebuilt index from {idx_url}")

  # untar
  result = subprocess.run(f'tar -xvf {idx_name}', shell=True, capture_output=False)
  if result.returncode != 0:
    raise RuntimeError(f"Failed to extract {idx_name}")

  # remove tar archive
  os.remove(idx_name)

  return


def _download_gtf_txt_file(ref_txome, ref_dir, gtf_txt_f):
  # get index url
  print('Downloading GTF txt file for ' + ref_txome)
  txt_url   = URLS_GTF_TXTS[ref_txome]

  # make output directory
  os.chdir(ref_dir)
  subprocess.run(f"wget -O {gtf_txt_f} {txt_url}", shell=True)

  return


def _make_10x_fasta_and_gtf_w_rrna(ref_dir, ref_txome):
  print(f"Creating {ref_txome} 10x genome with rRNAs")
  # get bash script to download gtf and fasta
  bash_f     = f"./scripts/build_10x_style_genomes/build_10x_style_{ref_txome}_genome_w_rRNAs.sh"
  bash_f     = os.path.realpath(bash_f)

  # create a new directory for the specified genome and switch to it
  gnome_dir  = os.path.join(ref_dir, ref_txome)
  os.makedirs(gnome_dir, exist_ok=True)
  os.chdir(gnome_dir)

  # run bash script that downloads gtf and 
  subprocess.run(bash_f, shell=True)

  # define files
  fasta_f   = os.path.join(gnome_dir, 'genome.fa')
  gtf_f     = os.path.join(gnome_dir, 'genes.gtf')
  print('Done!')

  return fasta_f, gtf_f


def _download_predefined_fasta_and_gtf(ref_dir, ref_txome):
  print(f'Downloading {ref_txome} genome from 10x')
  link          = URLS_10X_REFS[ref_txome]
  # get tarball 
  tball         = link.rsplit('/', 1)[-1]
  
  # create a new directory for the specified genome and switch to it
  gnome_dir     = os.path.join(ref_dir, ref_txome)
  os.makedirs(gnome_dir, exist_ok = True)
  os.chdir(gnome_dir)
        
  # download reference into that dir
  subprocess.run(f'wget {link}', shell=True)
        
  # list tar contents
  tar_out       = subprocess.run(f'tar -tzf {tball}', shell=True, capture_output=True, text=True)
  tball_all_fs  = tar_out.stdout.splitlines()
        
  # look for genome.fa and genes.gtf (or genes.gtf.gz) files and extract the
  patt          = re.compile(r'(genome\.fa|genes\.gtf(\.gz)?)$') 
  tball_filt_fs = [file for file in tball_all_fs if patt.search(file)]

  # extract everything
  for t in tball_filt_fs:
    ext_spell     = ['tar', '--extract', '--file=' + tball, '--strip-components=2', t]
    subprocess.run(ext_spell, check=True)

  # unzip
  gnome_fs = os.listdir()
  for f in gnome_fs:
    if f.endswith('.gtf.gz'):
      subprocess.run(f'gunzip {f}', shell=True, capture_output=False)

  # delete the tarball
  os.remove(tball)
  print('Done!')

  fasta_f   = os.path.join(gnome_dir, 'genome.fa')
  gtf_f     = os.path.join(gnome_dir, 'genes.gtf')

  return fasta_f, gtf_f


def _copy_custom_fasta_and_gtf(ref_dir, ref_txome, fasta_f, gtf_f):
  # get index url
  print('Copying fasta and gtf for ' + ref_txome)

  # create a new directory for the specified genome and switch to it
  os.makedirs(ref_dir, exist_ok = True)
  os.chdir(ref_dir)
  subprocess.run(f"rsync {fasta_f} genome.fa", shell=True)
  subprocess.run(f"rsync {gtf_f} genes.gtf", shell=True)
  print('Done.')

  fasta_f   = os.path.join(ref_dir, 'genome.fa')
  gtf_f     = os.path.join(ref_dir, 'genes.gtf')

  return fasta_f, gtf_f


def _build_index_w_simpleaf(ref_txome, idx_dir, has_decoy, fasta_f, gtf_f, n_cores = 8):
  print(f'Creating alevin index for {ref_txome} { "with decoys " if has_decoy else "" }in {idx_dir}')
   
  # define whether or not to include --decoy-paths flag
  decoy_flag  = f"--decoy-paths {fasta_f} " if has_decoy else ""

  # code for making index
  bash_script = f"""
  #!/bin/bash
  ulimit -n 2048

  # simpleaf configuration
  export ALEVIN_FRY_HOME="/tmp/alevin_fry_home"
  mkdir -p ${{ALEVIN_FRY_HOME}}
  if [ ! -d "${{ALEVIN_FRY_HOME}}" ]; then
    raise error "couldn't create ALEVIN_FRY_HOME directory in /tmp"
  fi
  simpleaf set-paths

  # change working directory to tmp directory
  cd ${{ALEVIN_FRY_HOME}}

  # set up this build
  TMP_IDX_DIR="${{ALEVIN_FRY_HOME}}/{ref_txome}"

  # simpleaf index
  simpleaf index \
    --output {idx_dir} \
    --fasta {fasta_f} \
    --gtf {gtf_f} \
    {decoy_flag} --overwrite --threads {n_cores} \
    --work-dir ${{TMP_IDX_DIR}} \
    --use-piscem

  # tidy up
  rm -rf ${{ALEVIN_FRY_HOME}}
  """

  # run bash script
  print(bash_script)
  subprocess.run(bash_script, shell=True, executable='/bin/bash', check=True)
  
  return


def _make_gtf_txt_file(gtf_f, gtf_txt_f):
  print(f'Creating txt files from gtf')
  # load gtf
  import pyranges as pr
  gtf         = pr.read_gtf(gtf_f, as_df = True)

  # restrict to just genes, remove some columns
  gene_annots = gtf[ gtf['Feature'] == 'gene' ]
  if "gene_biotype" in gene_annots.columns:
    gene_annots.rename(columns={
      'gene_biotype': 'gene_type'
    }, inplace=True)

  gene_annots = gene_annots[['gene_id', 'gene_name', 'gene_type', 'Chromosome', 'Start', 'End', 'Strand']]
  
  # Rename columns
  gene_annots.rename(columns={
    'gene_id': 'ensembl_id',
    'gene_name': 'symbol',
    'Chromosome': 'chromosome',
    'Start': 'start',
    'End': 'end',
    'Strand': 'strand'
  }, inplace=True)

  # check for any NAs in symbol
  gene_annots["symbol"] = gene_annots["symbol"].fillna(gene_annots["ensembl_id"])

  # calculate width and add gene_id column
  gene_annots['width']    = gene_annots['end'] - gene_annots['start'] + 1
  gene_annots['gene_id']  = gene_annots['symbol'] + '_' + gene_annots['ensembl_id']
  
  # do some sorting of chromosomes 
  chr_freq = gene_annots['chromosome'].value_counts()
  gene_annots['chr_freq'] = gene_annots['chromosome'].map(chr_freq)
  gene_annots_sorted = gene_annots.sort_values(by=['chr_freq', 'start', 'end'], ascending=[False, True, True])
  gene_annots_sorted = gene_annots_sorted.drop(columns=['chr_freq'])
  
  # make gene_id the first column
  gene_id_col = gene_annots_sorted.pop('gene_id')
  gene_annots_sorted.insert(0, 'gene_id', gene_id_col)
  
  # make sure there are no duplicated gene ids
  assert gene_annots_sorted['gene_id'].duplicated().sum() == 0

  # save
  with gzip.open(gtf_txt_f, 'wt') as f:
    gene_annots_sorted.to_csv(f, sep='\t', index=False)
      
  return


def _make_index_params_yaml(yaml_f, ref_txome, fasta_f, index_dir, gtf_f, gtf_txt_f, mito_str, 
  has_decoy, has_rrna, is_prebuilt, is_tenx):
  param_ls  = {
    "reference":    ref_txome, 
    "fasta_f":      fasta_f, 
    "index_dir":    index_dir, 
    "gtf_f":        gtf_f, 
    "gene_info_f":  gtf_txt_f, 
    "mito_str":     mito_str, 
    "has_decoy":    has_decoy, 
    "has_rrna":     has_rrna, 
    "is_prebuilt":  is_prebuilt, 
    "is_tenx":      is_tenx
  }
  with open(yaml_f, 'w') as f:
    yaml.dump(param_ls, f)

  return


def get_xgboost_source_files(parameters):
  if parameters.get('is_prebuilt'):
    return []
  directory = pathlib.Path(parameters['src_dir'])
  tag = parameters['ref_tag']
  return [str(path) for path in directory.glob(f'{tag}_*') if path.is_file() and
    path.name.endswith(('xgboost_model.json','allowed_cls.csv','selected_genes.txt',
      'label_specs.csv','coarse_label_specs.csv'))]


def get_xgboost_parameters(config):
  xgboost_ls = config.get('xgboost', [])
  SETUP_LS   = []

  # always include prebuilt classifiers
  for name in URLS_XGBOOSTS:
    SETUP_LS.append({'name': name, 'is_prebuilt': True})

  # add user-trained classifiers from config
  for spec in xgboost_ls:
    name, ref_tag, src_dir = _resolve_xgboost_spec(spec)
    if name in URLS_XGBOOSTS:
      raise ValueError(f"xgboost name '{name}' conflicts with a prebuilt classifier name")
    if not os.path.isdir(src_dir):
      raise FileNotFoundError(f"xgboost classifier source directory does not exist: {src_dir}")
    required = [f'{ref_tag}_xgboost_model.json', f'{ref_tag}_allowed_cls.csv', f'{ref_tag}_selected_genes.txt']
    for fname in required:
      if not os.path.isfile(os.path.join(src_dir, fname)):
        raise FileNotFoundError(f"Required xgboost file not found: {os.path.join(src_dir, fname)}")
    SETUP_LS.append({'name': name, 'ref_tag': ref_tag, 'src_dir': src_dir,
                     'is_prebuilt': False})

  setup_names = [s['name'] for s in SETUP_LS]
  if len(setup_names) != len(set(setup_names)):
    raise KeyError("Duplicated xgboost classifier names are not allowed!")

  SETUP_LS = dict(zip(setup_names, SETUP_LS))
  return SETUP_LS


def _resolve_xgboost_spec(spec):
  import pathlib

  if spec.get('src_dir'):
    if spec.get('config'):
      raise ValueError('Specify config or src_dir, not both')
    src_dir = str(pathlib.Path(spec['src_dir']).resolve())
    tags = [p.name.removesuffix('_xgboost_model.json') for p in pathlib.Path(src_dir).glob('*_xgboost_model.json')]
    tag = spec.get('xgboost_tag')
    if tag is None:
      if len(tags) != 1:
        raise ValueError('Specify xgboost_tag when src_dir does not contain exactly one model')
      tag = tags[0]
    return spec['name'], tag, src_dir
  config_f = spec['config']
  if not os.path.isfile(config_f):
    raise FileNotFoundError(f"config file {config_f} does not exist")

  with open(config_f, 'r') as f:
    cfg = yaml.safe_load(f)

  zoom_name = spec.get('zoom_name')
  is_join = 'join' in cfg

  if is_join:
    if zoom_name is not None:
      raise ValueError("zoom_name is not supported for join configs")
    if 'train_xgboost' not in cfg:
      raise ValueError(f"Config file {config_f} does not contain a 'train_xgboost' section")
    join_name = cfg['join']['name']
    join_dir  = cfg['join']['proj_dir']
    raw_tag   = cfg['train_xgboost'].get('xgboost_tag')
    ref_tag   = f"xgboost_{raw_tag}" if raw_tag else f"xgboost_{join_name}"
    src_dir   = os.path.join(join_dir, 'output', f'{join_name}_train_xgboost')
  elif zoom_name is not None:
    if 'zoom' not in cfg:
      raise ValueError(f"Config file {config_f} does not contain a 'zoom' section")
    zoom_yamls = cfg['zoom']
    zoom_ref_tag = _resolve_zoom_xgboost_ref_tag(zoom_yamls, zoom_name, cfg)
    ref_tag   = zoom_ref_tag
    proj_dir  = cfg['project']['proj_dir']
    short_tag = cfg['project']['short_tag']
    src_dir   = os.path.join(proj_dir, 'output', f'{short_tag}_zoom', zoom_name, 'train_xgboost')
  else:
    if 'train_xgboost' not in cfg:
      raise ValueError(f"Config file {config_f} does not contain a 'train_xgboost' section")
    full_tag  = cfg['project']['full_tag']
    raw_tag   = cfg['train_xgboost'].get('xgboost_tag')
    ref_tag   = f"xgboost_{raw_tag}" if raw_tag else f"xgboost_{full_tag}"
    proj_dir  = cfg['project']['proj_dir']
    short_tag = cfg['project']['short_tag']
    src_dir   = os.path.join(proj_dir, 'output', f'{short_tag}_train_xgboost')

  return spec.get('name', ref_tag), ref_tag, src_dir


def _resolve_zoom_xgboost_ref_tag(zoom_yamls, zoom_name, project_config):
  import pathlib
  proj_dir = pathlib.Path(project_config['project']['proj_dir'])
  for zoom_yaml_f in zoom_yamls:
    zoom_yaml_path = pathlib.Path(zoom_yaml_f)
    if not zoom_yaml_path.is_absolute():
      zoom_yaml_path = proj_dir / zoom_yaml_path
    if not zoom_yaml_path.is_file():
      continue
    with open(zoom_yaml_path) as f:
      zoom_cfg = yaml.safe_load(f)
    if zoom_cfg.get('zoom', {}).get('name') != zoom_name:
      continue
    if 'train_xgboost' not in zoom_cfg:
      raise ValueError(f"Zoom '{zoom_name}' does not have a train_xgboost section")
    raw_tag = zoom_cfg['train_xgboost'].get('xgboost_tag')
    if raw_tag:
      return f"xgboost_{raw_tag}"
    full_tag = project_config['project']['full_tag']
    return f"xgboost_{full_tag}_zoom_{zoom_name}"
  raise ValueError(
    f"Zoom '{zoom_name}' not found in config zoom YAMLs: {zoom_yamls}")


def add_xgboost_classifier(scdata_dir, name, ref_tag, src_dir, is_prebuilt):
  dest_dir = os.path.join(scdata_dir, 'xgboost', name)
  os.makedirs(dest_dir, exist_ok=True)

  if is_prebuilt:
    _install_builtin_xgboost_model(name, dest_dir)
  else:
    file_pairs = [
      (f'{ref_tag}_xgboost_model.json', f'{name}_xgboost_model.json'),
      (f'{ref_tag}_allowed_cls.csv', f'{name}_allowed_cls.csv'),
      (f'{ref_tag}_selected_genes.txt', f'{name}_selected_genes.txt'),
    ]
    for src_name, dst_name in file_pairs:
      shutil.copy2(os.path.join(src_dir, src_name), os.path.join(dest_dir, dst_name))

    for suffix in ['label_specs.csv','coarse_label_specs.csv']:
      source = os.path.join(src_dir, f'{ref_tag}_{suffix}')
      if os.path.isfile(source):
        shutil.copy2(source, os.path.join(dest_dir, f'{name}_{suffix}'))

  manifest_f = os.path.join(dest_dir, f'{name}_manifest.json')
  if not is_prebuilt:
    import json
    files = [f'{name}_{suffix}' for suffix in ['xgboost_model.json', 'allowed_cls.csv', 'selected_genes.txt']]
    for suffix in ['label_specs.csv','coarse_label_specs.csv']:
      path = os.path.join(dest_dir, f'{name}_{suffix}')
      if os.path.isfile(path):
        files.append(os.path.basename(path))
    with open(manifest_f, 'w') as stream:
      json.dump({'name': name, 'model_id': name, 'files': files}, stream, indent=2)

  print(f"Installed xgboost classifier '{name}' to {dest_dir}")


def _install_builtin_xgboost_model(name, dest_dir):

  model_manifest = builtin_models()[name]
  expected_files  = set(model_manifest['files'])
  dest_dir        = pathlib.Path(dest_dir)
  dest_dir.parent.mkdir(parents = True, exist_ok = True)

  # Download into a temporary sibling directory; leave installed files untouched.
  with tempfile.TemporaryDirectory(dir = dest_dir.parent) as temporary_dir:
    staging_dir = pathlib.Path(temporary_dir)
    download_f  = staging_dir / 'download.tar.gz'
    urllib.request.urlretrieve(model_manifest['url'], download_f)

    # Accept the model's top-level directory and its expected regular files only.
    found_files = set()
    with tarfile.open(download_f, 'r:gz') as archive:
      for member in archive.getmembers():
        member_path = pathlib.Path(member.name)
        is_model_directory = (
          member.isdir() and member_path.parts == (model_manifest['model_id'],))
        if is_model_directory:
          continue

        is_expected_file = (
          member.isfile()
          and len(member_path.parts) == 2
          and member_path.parts[0] == model_manifest['model_id']
          and member_path.name in expected_files
          and member_path.name not in found_files)
        if not is_expected_file:
          raise ValueError(f'Unexpected model archive member: {member.name}')

        # Stage each file before considering installation.
        staged_f = staging_dir / member_path.name
        with archive.extractfile(member) as source_stream, staged_f.open('wb') as target_stream:
          shutil.copyfileobj(source_stream, target_stream)
        found_files.add(member_path.name)

    # A valid archive must contain every required file, with no duplicates.
    if found_files != expected_files:
      raise ValueError(f'Incomplete model archive for {name}')

    # Retire obsolete declared outputs, such as evaluations from the previous
    # model. Keep any unrelated user files in the model directory.
    manifest_f = dest_dir / f'{name}_manifest.json'
    previous_files = set()
    if manifest_f.is_file():
      previous_files = set(json.loads(manifest_f.read_text())['files'])
      if any(pathlib.PurePosixPath(filename).name != filename for filename in previous_files):
        raise ValueError('Installed model manifest contains invalid filenames')

    # Install only after the entire staged archive passes the member checks.
    dest_dir.mkdir(exist_ok = True)
    for filename in found_files:
      shutil.copy2(staging_dir / filename, dest_dir / filename)
    for filename in sorted(previous_files - expected_files):
      (dest_dir / filename).unlink(missing_ok = True)
    manifest_f.write_text(json.dumps(model_manifest, indent = 2) + '\n')

def save_available_xgboost_csv(csv_f, scdata_dir, names):
  rows = []
  for name in names:
    xgb_dir = os.path.join(scdata_dir, 'xgboost', name)
    model_f = os.path.join(xgb_dir, f'{name}_xgboost_model.json')
    cls_f   = os.path.join(xgb_dir, f'{name}_allowed_cls.csv')
    genes_f = os.path.join(xgb_dir, f'{name}_selected_genes.txt')
    from train_xgboost import get_xgboost_model_info
    identity = get_xgboost_model_info(model_f, name)
    rows.append({
      **identity,
      'model':       name,
      'model_f':     model_f,
      'cls_f':       cls_f,
      'genes_f':     genes_f,
      'label_specs_f': str(pathlib.Path(xgb_dir) / f'{name}_label_specs.csv') if os.path.isfile(os.path.join(xgb_dir,f'{name}_label_specs.csv')) else '',
      'coarse_label_specs_f': str(pathlib.Path(xgb_dir) / f'{name}_coarse_label_specs.csv') if os.path.isfile(os.path.join(xgb_dir,f'{name}_coarse_label_specs.csv')) else '',
    })
  models_df = pl.from_dicts(rows)
  if pathlib.Path(csv_f).is_file():
    installed_df = pl.read_csv(csv_f)
    custom_df = installed_df.filter(~pl.col('model').is_in(names))
    for record in custom_df.iter_rows(named = True):
      for key in ('model_f', 'cls_f', 'genes_f'):
        if not pathlib.Path(record[key]).is_file():
          raise FileNotFoundError(f"Registered model file missing: {record[key]}")
      get_xgboost_model_info(record['model_f'], record['model'])
    models_df = pl.concat([models_df, custom_df], how = 'diagonal_relaxed')
  if models_df['model'].n_unique() != len(models_df):
    raise ValueError('Installed classifier names must be unique')
  models_df.write_csv(csv_f)
  print(f"Saved available classifiers CSV with {len(models_df)} entries to {csv_f}")


def save_index_params_csv(csv_f, yaml_fs):
  # check yamls exist
  assert all([ os.path.isfile(f) for f in yaml_fs]), "not all yaml files exist"

  # get data we need from each one
  df_data = []
  for yaml_f in yaml_fs:
    with open(yaml_f) as f:
      yaml_ls = yaml.load(f, Loader=yaml.FullLoader)
      ref_type = "probe_set" if yaml_ls.get('is_probe_set', False) else "ref_txome"
      # ref_txomes are their own annotation source; probe sets record which one they used
      ref_name = yaml_ls.get('reference') or yaml_ls.get('ref_txome')
      df_data.append({
        "reference":      ref_name,
        "reference_type": ref_type,
        "mito_str":       yaml_ls.get('mito_str'),
        "gene_info_f":    yaml_ls.get('gene_info_f') or yaml_ls.get('gtf_txt_f'),
        "chemistry":      yaml_ls.get('chemistry') or "",
        "annotation":     yaml_ls.get('annotation') or (ref_name if ref_type == "ref_txome" else "")
      })

  # create DataFrame, save
  params_df = pl.DataFrame(df_data)
  params_df.write_csv(csv_f)


if __name__ == "__main__":
  # set up parser
  parser      = argparse.ArgumentParser()
  subparsers  = parser.add_subparsers(dest="function_name", help="Name of the function to run")

  # parser for get_scprocess_data
  getdata     = subparsers.add_parser('get_scprocess_data')
  getdata.add_argument('scdata_dir', type = str)

  # Cell Ranger is a separate vendor download used for whitelist extraction.
  getranger = subparsers.add_parser('get_cellranger_data')
  getranger.add_argument('scdata_dir', type = str)
  getranger.add_argument('cr_url', type = str)
  getranger.add_argument('wl_lu_f', type = str)
  getranger.add_argument('cr_version_f', type = str)

  # parsers for set_up_txome_index
  get_af      = subparsers.add_parser('set_up_txome_index')
  get_af.add_argument('scdata_dir', type = str)
  get_af.add_argument('genome', type = str, help = 'genome name')
  get_af.add_argument('fasta_f', type = str, help = 'path to fasta file')
  get_af.add_argument('gtf_f', type = str, help = 'path to gtf file')
  get_af.add_argument('index_dir', type =str, help = 'path to prebuilt alevin index' )
  get_af.add_argument('mito_str', type = str, help = 'mitochondrial gene identifier')
  get_af.add_argument('is_prebuilt', type = str, 
    help = 'bool value defining whether or not the user has specified a prebuilt index')
  get_af.add_argument('is_tenx', type = str, 
    help = 'bool value defining whether or not the user has specified an ref genome provided by 10x')
  get_af.add_argument('has_decoy', type = str, 
    help = 'bool value defining whether or not to use decoys when building indices with simpleaf')
  get_af.add_argument('has_rrna', type = str, 
    help = 'bool value defining whether or not to include ribosomal rrnas for simpleaf index')
  get_af.add_argument('cores', type = int)

  # parsers for save_index_params_csv
  save_csv    = subparsers.add_parser('save_index_params_csv')
  save_csv.add_argument('csv_f', type = str)
  save_csv.add_argument('yaml_fs', type = str, nargs = "+", help = 'list of yaml files')

  # parser for set_up_probe_set_index
  get_ps      = subparsers.add_parser('set_up_probe_set_index')
  get_ps.add_argument('scdata_dir', type = str)
  get_ps.add_argument('probe_set_name', type = str, help = 'probe set name (e.g. human_v1)')
  get_ps.add_argument('probe_csv', type = str,
    help = 'path to a local 10x-format probe set CSV, or "None" for 10x probe sets (downloaded)')
  get_ps.add_argument('mito_str', type = str, help = 'regex matching mitochondrial gene symbols')
  get_ps.add_argument('chemistry', type = str, help = 'flex chemistry the probe set is used with')
  get_ps.add_argument('annotation', type = str,
    help = 'reference transcriptome to take gene annotation from (e.g. mouse_2024)')
  get_ps.add_argument('is_tenx', type = str,
    help = 'bool value defining whether this is a predesigned 10x probe set')
  get_ps.add_argument('cores', type = int)

  # parser for add_xgboost_classifier
  add_xgb = subparsers.add_parser('add_xgboost_classifier')
  add_xgb.add_argument('scdata_dir', type=str)
  add_xgb.add_argument('name', type=str)
  add_xgb.add_argument('ref_tag', type=str)
  add_xgb.add_argument('src_dir', type=str)
  add_xgb.add_argument('is_prebuilt', type=str)

  # parser for save_available_xgboost_csv
  save_xgb_csv = subparsers.add_parser('save_available_xgboost_csv')
  save_xgb_csv.add_argument('csv_f', type=str)
  save_xgb_csv.add_argument('scdata_dir', type=str)
  save_xgb_csv.add_argument('names', type=str, nargs='+')

  # decide which function
  args = parser.parse_args()
  if args.function_name == 'get_scprocess_data':
    get_scprocess_data(args.scdata_dir)
  elif args.function_name == 'get_cellranger_data':
    get_cellranger_data(args.scdata_dir, args.cr_url, args.wl_lu_f, args.cr_version_f)
  elif args.function_name == 'set_up_txome_index':
    set_up_txome_index(args.scdata_dir, args.genome, args.fasta_f, args.gtf_f, args.index_dir, args.mito_str,
      _safe_boolean(args.is_prebuilt), _safe_boolean(args.is_tenx),
      _safe_boolean(args.has_decoy), _safe_boolean(args.has_rrna), args.cores)
  elif args.function_name == 'save_index_params_csv':
    save_index_params_csv(args.csv_f, args.yaml_fs)
  elif args.function_name == 'set_up_probe_set_index':
    set_up_probe_set_index(args.scdata_dir, args.probe_set_name, args.probe_csv, args.mito_str,
      args.chemistry, args.annotation, _safe_boolean(args.is_tenx), args.cores)
  elif args.function_name == 'add_xgboost_classifier':
    add_xgboost_classifier(args.scdata_dir, args.name, args.ref_tag, args.src_dir,
      _safe_boolean(args.is_prebuilt))
  elif args.function_name == 'save_available_xgboost_csv':
    save_available_xgboost_csv(args.csv_f, args.scdata_dir, args.names)
  else:
    parser.print_help()
