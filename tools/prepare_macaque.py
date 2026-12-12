#!/usr/bin/env python3
"""Losslessly stage the anatomically sampled HMBA rhesus ventral pallidum.

The immutable 20261130 ABC manifest points to the 20261031 matrix/taxonomy.
Selection is by the source dissection libraries, never by a cell-type label.
HTTP range requests select rows of the raw CSR matrix; the 15 GB matrix is
not downloaded. Published labels and UMAP coordinates remain unchanged.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import time
from urllib.request import Request, urlopen

import fsspec
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

DATASET_ID = 'hmba_macaque'
RELEASE = 'releases/20261130/manifest.json'
RELEASE_SHA256 = 'e354db649b1fc2ba9ed8a3cecfec0e59dcb000afeb972d172a15b47478dac0ba'
SOURCE_VERSION = '20261031'
MATRIX_ETAG = '24d33e89ed886aed59a42360a861bd69-1835'
BASE = 'https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com/'
DIRECTORY = 'HMBA-10xMultiome-BG-Cross-Species'
TAXONOMY = 'HMBA-BG-taxonomy'
EXPECTED_LIBRARIES = {
    'L8XR_240118_21_C03': 'QM23.50.002',
    'L8XR_240208_01_B04': 'QM23.50.003',
}


def write_json(path: Path, value, *, pretty=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, ensure_ascii=False, allow_nan=False,
                               indent=2 if pretty else None,
                               separators=None if pretty else (',', ':')),
                    encoding='utf-8')


def digest(path: Path, algorithm='sha256'):
    h = hashlib.new(algorithm)
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def download(url: str, path: Path, *, expected_size=None, expected_md5=None,
             expected_sha256=None):
    """Cache a whole small/metadata object, validating the pinned source hash."""
    def valid():
        return (path.is_file()
                and (expected_size is None or path.stat().st_size == expected_size)
                and (expected_md5 is None or digest(path, 'md5') == expected_md5)
                and (expected_sha256 is None or digest(path) == expected_sha256))
    if valid():
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + '.part')
    for attempt in range(3):
        try:
            with urlopen(Request(url, headers={'Accept-Encoding': 'identity'}), timeout=60) as source, temporary.open('wb') as target:
                for block in iter(lambda: source.read(8 * 1024 * 1024), b''):
                    target.write(block)
            temporary.replace(path)
            if not valid():
                raise ValueError(f'Source size/hash mismatch: {url}')
            print(f'Verified metadata: {path.name} ({path.stat().st_size:,} bytes)', flush=True)
            return path
        except Exception:
            if attempt == 2:
                raise
            time.sleep(1 + attempt)


def metadata_entry(manifest, directory, name):
    entry = manifest['file_listing'][directory]['metadata'][name]['files']['csv']
    assert entry['version'] == SOURCE_VERSION
    return entry


def filtered_csv(path, cell_ids):
    """Keep the requested nuclei without loading two million metadata rows."""
    selected = []
    for block in pd.read_csv(path, chunksize=200_000, dtype={'cell_label': str}):
        selected.append(block.loc[block.cell_label.isin(cell_ids)])
    return pd.concat(selected, ignore_index=True).set_index('cell_label', verify_integrity=True)


def read_h5_column(group, name, rows=None):
    """Read the minimal AnnData dataframe encodings used by this pinned H5AD."""
    value = group[name]
    if isinstance(value, h5py.Dataset):
        if h5py.check_string_dtype(value.dtype):
            return value.asstr()[:] if rows is None else value.asstr()[rows]
        return value[:] if rows is None else value[rows]
    assert value.attrs.get('encoding-type') == 'categorical', name
    categories = value['categories'].asstr()[:]
    codes = value['codes'][:] if rows is None else value['codes'][rows]
    assert (codes >= 0).all(), f'Missing source metadata in {name}'
    return categories[codes]


def select_matrix_rows(handle, libraries):
    obs = handle['obs']
    library_codes = obs['library_label']['codes'][:]
    library_categories = obs['library_label']['categories'].asstr()[:]
    chosen_codes = np.flatnonzero(np.isin(library_categories, libraries.index))
    assert len(chosen_codes) == len(libraries)
    positions = np.flatnonzero(np.isin(library_codes, chosen_codes))
    assert 0 < len(positions) < 65536, 'u16-gzip requires fewer than 65,536 cells'
    labels = read_h5_column(obs, obs.attrs['_index'], positions)
    selected = pd.DataFrame(index=pd.Index(labels, name='cell_label'))
    assert selected.index.is_unique
    for column in ['cell_barcode', 'barcoded_cell_sample_label', 'donor_label',
                   'library_label', 'alignment_job_id']:
        selected[column] = read_h5_column(obs, column, positions)
    assert all(EXPECTED_LIBRARIES[r.library_label] == r.donor_label
               for r in selected.itertuples())
    return positions, selected


def extract_counts(handle, positions, n_genes):
    x = handle['X']
    assert x.attrs.get('encoding-type') == 'csr_matrix'
    assert tuple(x.attrs['shape'])[1] == n_genes
    ptr = x['indptr'][:]
    blocks = []
    block_ids = np.unique(positions // 512)
    for n, block in enumerate(block_ids):
        chosen = positions[positions // 512 == block]
        lo, hi = int(chosen[0]), int(chosen[-1]) + 1
        start, stop = int(ptr[lo]), int(ptr[hi])
        local = sparse.csr_matrix((x['data'][start:stop], x['indices'][start:stop],
                                   ptr[lo:hi + 1] - start), shape=(hi - lo, n_genes))
        blocks.append(local[chosen - lo])
        if n % 10 == 0 or n + 1 == len(block_ids):
            print(f'Extracted matrix block {n + 1}/{len(block_ids)}', flush=True)
    matrix = sparse.vstack(blocks, format='csr')
    matrix.sum_duplicates()
    matrix.eliminate_zeros()
    matrix.sort_indices()
    assert matrix.shape == (len(positions), n_genes)
    assert np.isfinite(matrix.data).all() and (matrix.data > 0).all()
    assert np.equal(matrix.data, np.floor(matrix.data)).all()
    assert matrix.data.max() <= 65535
    return matrix.astype(np.uint16)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache', type=Path, default=Path('abc-cache'))
    parser.add_argument('--output', type=Path, default=Path('staging/hmba_macaque'))
    parser.add_argument('--csr-output', type=Path, default=Path('staging/hmba_macaque-counts.npz'))
    args = parser.parse_args()
    started = time.monotonic()
    manifest_path = download(BASE + RELEASE, args.cache / RELEASE,
                             expected_sha256=RELEASE_SHA256)
    manifest = json.loads(manifest_path.read_text())
    entries = {}
    for directory, names in [
        (DIRECTORY, ['donor', 'library', 'gene']),
        (TAXONOMY, ['cell_2d_embedding_coordinates', 'cell_to_cluster_membership',
                    'cluster_to_cluster_annotation_membership'])
    ]:
        for name in names:
            entries[(directory, name)] = metadata_entry(manifest, directory, name)

    def fetch(item):
        key, entry = item
        path = download(entry['url'], args.cache / entry['relative_path'],
                        expected_size=entry['size'], expected_md5=entry['file_hash'])
        return key, path

    with ThreadPoolExecutor(max_workers=4) as pool:
        files = dict(pool.map(fetch, entries.items()))
    donors = pd.read_csv(files[(DIRECTORY, 'donor')]).set_index('donor_label', verify_integrity=True)
    libraries = pd.read_csv(files[(DIRECTORY, 'library')]).set_index('library_label', verify_integrity=True)
    rhesus = donors.index[donors.species_scientific_name.eq('Macaca mulatta')]
    libraries = libraries.loc[libraries.region_of_interest_label.eq('VeP') & libraries.donor_label.isin(rhesus)].copy()
    assert libraries.donor_label.to_dict() == EXPECTED_LIBRARIES
    assert libraries.cell_specimen_type.eq('Nuclei').all()

    matrix_entry = manifest['file_listing'][DIRECTORY]['expression_matrices'][DIRECTORY]['raw']['files']['h5ad']
    assert matrix_entry['version'] == SOURCE_VERSION
    assert matrix_entry['file_hash'] == '35dbaad0d1e30b096e8f96dcd87e719c'
    with urlopen(Request(matrix_entry['url'], method='HEAD'), timeout=60) as response:
        assert int(response.headers['Content-Length']) == matrix_entry['size']
        matrix_etag = response.headers['ETag'].strip('"')
        # S3 multipart ETags are distinct from the complete-object MD5 supplied
        # by the release manifest. Pin both, without claiming to recompute MD5.
        assert matrix_etag == MATRIX_ETAG, 'Source matrix ETag changed'
    # trust_env supports proxy-based execution without changing public-source URLs.
    remote = fsspec.open(matrix_entry['url'], 'rb', block_size=2 * 1024 * 1024,
                        cache_type='blockcache', cache_options={'maxblocks': 64},
                        client_kwargs={'trust_env': True}).open()
    matrix_started = time.monotonic()
    with remote, h5py.File(remote, 'r') as handle:
        assert remote.size == matrix_entry['size']
        positions, selected = select_matrix_rows(handle, libraries)
        print('Anatomically sampled macaque VeP nuclei:', len(selected), flush=True)
        print('Per-donor counts:', selected.donor_label.value_counts().to_dict(), flush=True)
        genes_table = pd.read_csv(files[(DIRECTORY, 'gene')]).set_index('gene_identifier', verify_integrity=True)
        identifiers = read_h5_column(handle['var'], handle['var'].attrs['_index'])
        symbols = genes_table.reindex(identifiers).gene_symbol
        assert symbols.notna().all() and len(identifiers) == 16630
        assert np.array_equal(symbols.to_numpy(), read_h5_column(handle['var'], 'gene_symbol'))
        ambiguous = symbols.str.upper().duplicated(keep=False)
        genes = [f'{symbol} [{identifier}]' if duplicate else str(symbol)
                 for identifier, symbol, duplicate in zip(identifiers, symbols, ambiguous)]
        assert len(set(g.upper() for g in genes)) == len(genes)
        matrix = extract_counts(handle, positions, len(genes))
        range_metrics = {'requests': remote.cache.miss_count,
                         'bytes_requested': remote.cache.total_requested_bytes,
                         'seconds': round(time.monotonic() - matrix_started, 3),
                         'full_source_bytes': matrix_entry['size']}
    print('Matrix range access:', range_metrics, flush=True)

    coords = filtered_csv(files[(TAXONOMY, 'cell_2d_embedding_coordinates')], selected.index)
    membership = filtered_csv(files[(TAXONOMY, 'cell_to_cluster_membership')], selected.index)
    selected = selected.join(coords[['x', 'y']], validate='one_to_one').join(
        membership[['cluster_alias', 'cluster_label']], validate='one_to_one')
    assert selected[['x', 'y', 'cluster_alias', 'cluster_label']].notna().all().all()
    assert np.isfinite(selected[['x', 'y']].to_numpy()).all()
    terms = pd.read_csv(files[(TAXONOMY, 'cluster_to_cluster_annotation_membership')])
    hierarchy = terms.pivot(index='cluster_alias', columns='cluster_annotation_term_set_name',
                            values='cluster_annotation_term_name')
    levels = ['Neighborhood', 'Class', 'Subclass', 'Group']
    assert all(level in hierarchy for level in levels)
    selected = selected.join(hierarchy[levels], on='cluster_alias', validate='many_to_one')
    assert selected[levels].notna().all().all()
    selected = selected.join(donors, on='donor_label', validate='many_to_one')
    selected = selected.join(libraries.drop(columns=['donor_label', 'barcoded_cell_sample_label']),
                             on='library_label', validate='many_to_one')
    totals = np.asarray(matrix.sum(axis=1, dtype=np.int64)).ravel()
    assert (totals > 0).all()

    cells = []
    for label, row in selected.iterrows():
        cells.append(dict(
            id=str(label), x=float(row.x), y=float(row.y), cluster=str(row.Group),
            original_cluster=str(row.cluster_alias), cluster_label=str(row.cluster_label),
            celltype=str(row.Class), neuronal_celltype=str(row.Subclass),
            neighborhood=str(row.Neighborhood), Class=str(row.Class),
            Subclass=str(row.Subclass), Group=str(row.Group),
            sample=str(row.donor_label), donor=str(row.donor_label),
            sex=str(row.donor_sex).lower(), age=str(row.donor_age),
            age_value=float(row.donor_age_value), age_unit=str(row.donor_age_unit),
            species_scientific_name=str(row.species_scientific_name),
            species_taxon=str(row.donor_species), library=str(row.library_label),
            cell_barcode=str(row.cell_barcode),
            barcoded_cell_sample_label=str(row.barcoded_cell_sample_label),
            alignment_job_id=str(row.alignment_job_id),
            specimen_dissected_roi_label=str(row.specimen_dissected_roi_label),
            enrichment_population=str(row.enrichment_population),
            library_method=str(row.library_method), study='HMBA', region='VeP'))
    result = dict(
        dataset_id=DATASET_ID, species='macaque', study='HMBA',
        species_scientific_names=['Macaca mulatta'],
        source_release=RELEASE, source_version=SOURCE_VERSION,
        source_matrix='allen-brain-cell-atlas/' + matrix_entry['relative_path'],
        source_url=matrix_entry['url'], license='CC BY-NC 4.0',
        encoding='u16-gzip', units='log1p(CP10K) of aligned-gene counts',
        embedding='Published HMBA cross-species embedding, rhesus macaque VeP subset',
        genes=genes, gene_identifiers=identifiers.tolist(), cells=cells, totals=totals.tolist())
    args.output.mkdir(parents=True, exist_ok=True)
    write_json(args.output / 'index.json', result)
    matrix_csc = matrix.tocsc()
    matrix_csc.sort_indices()
    genes_dir = args.output / 'genes'
    genes_dir.mkdir(exist_ok=True)
    if any(genes_dir.glob('*.bin.gz')):
        existing = {p.name for p in genes_dir.glob('*.bin.gz')}
        assert existing <= {f'{j}.bin.gz' for j in range(len(genes))}, 'Stale output files'
    verified_totals = np.zeros(len(cells), dtype=np.int64)
    for j in range(len(genes)):
        lo, hi = matrix_csc.indptr[j:j + 2]
        payload = np.concatenate((matrix_csc.indices[lo:hi], matrix_csc.data[lo:hi])).astype('<u2').tobytes()
        path = genes_dir / f'{j}.bin.gz'
        path.write_bytes(gzip.compress(payload, mtime=0))
        decoded = np.frombuffer(gzip.decompress(path.read_bytes()), dtype='<u2')
        count = len(decoded) // 2
        assert np.array_equal(decoded[:count], matrix_csc.indices[lo:hi])
        assert np.array_equal(decoded[count:], matrix_csc.data[lo:hi])
        verified_totals[decoded[:count]] += decoded[count:]
    assert np.array_equal(totals, verified_totals)
    args.csr_output.parent.mkdir(parents=True, exist_ok=True)
    sparse.save_npz(args.csr_output, matrix, compressed=True)

    group_summary = []
    for group, records in selected.groupby('Group', sort=True):
        record = {'group': group, 'nuclei': len(records)}
        for level in ['Neighborhood', 'Class', 'Subclass']:
            values = records[level].unique().tolist()
            assert len(values) == 1, f'{group} has ambiguous {level}'
            record[level.lower()] = values[0]
        record['source_clusters'] = sorted(records.cluster_label.unique().tolist())
        group_summary.append(record)
    donor_summary = []
    for donor, records in selected.groupby('donor_label', sort=True):
        r = records.iloc[0]
        donor_summary.append(dict(donor=donor, nuclei=len(records), sex=r.donor_sex,
                                  age=r.donor_age, species=r.species_scientific_name,
                                  libraries=sorted(records.library_label.unique().tolist())))
    library_summary = []
    for library, records in selected.groupby('library_label', sort=True):
        r = records.iloc[0]
        library_summary.append(dict(library=library, donor=r.donor_label, nuclei=len(records),
                                    region=r.region_of_interest_label,
                                    specimen_dissected_roi_label=r.specimen_dissected_roi_label,
                                    enrichment_population=r.enrichment_population,
                                    method=r.library_method))
    source_records = [dict(name=f'{directory}/{name}', **entry,
                           downloaded_md5_verified=True)
                      for (directory, name), entry in entries.items()]
    source_records.append(dict(name='aligned raw expression', **matrix_entry,
                               downloaded_md5_verified=False,
                               source_etag_verified=matrix_etag,
                               access='HTTP ranges; full-object hash recorded, not recomputed'))
    qc = dict(
        dataset_id=DATASET_ID, species='macaque', study='HMBA', region='VeP',
        source_release=RELEASE, source_version=SOURCE_VERSION,
        source_manifest_sha256=RELEASE_SHA256, source_files=source_records,
        nuclei=len(cells), genes=len(genes), genes_roundtrip_verified=len(genes),
        excluded_without_annotation=0, donors=selected.donor_label.value_counts().to_dict(),
        libraries=selected.library_label.value_counts().to_dict(),
        counts_sum=int(totals.sum()), nonzero_counts=int(matrix.nnz),
        maximum_raw_count=int(matrix.data.max()),
        ambiguous_gene_symbols=int(ambiguous.sum()), populations=len(group_summary),
        source_clusters=int(selected.cluster_alias.nunique()),
        normalization='aligned gene counts only',
        cell_selection='Macaca mulatta donors and anatomical VeP dissection libraries in pinned source metadata',
        source_cell_order='ascending row index in the pinned raw H5AD',
        cell_ids_sha256=hashlib.sha256(json.dumps([c['id'] for c in cells], ensure_ascii=False,
                                                 separators=(',', ':')).encode()).hexdigest(),
        staged_manifest_sha256=digest(args.output / 'index.json'), range_access=range_metrics,
        elapsed_seconds=round(time.monotonic() - started, 3))
    write_json(args.output / 'qc.json', qc, pretty=True)
    write_json(args.output / 'annotation-summary.json',
               dict(dataset_id=DATASET_ID, source_release=RELEASE, groups=group_summary,
                    donors=donor_summary, libraries=library_summary), pretty=True)
    print(json.dumps({k: v for k, v in qc.items() if k != 'source_files'}, indent=2), flush=True)


if __name__ == '__main__':
    main()
