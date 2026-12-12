#!/usr/bin/env python3
"""Preserve the deployed human bytes and add the verified macaque dataset."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path, PurePosixPath
import shutil
import tarfile
from urllib.request import urlopen
import zipfile

from prepare_macaque import download, write_json

HUMAN_TREE_SHA256 = '7216ff9888ffabc3a42f33b398881a4a9b5f207ff78f75d47034b2e6fc749bb9'
HUMAN_MANIFEST_SHA256 = '4a86cf5aff3c00ef742bb8e54459121967c513bd210ad928dbc13137c736202e'
HUMAN_FILES = 16685
HUMAN_BYTES = 229988023
HUMAN_URL = 'https://kravitzlab.github.io/VPViz-HMBA/data/human'
MACAQUE_MANIFEST_SHA256 = 'f1532d3cfa8b6cdf3cdc1988c5b053e7768cef7e91778d85544964b94b32155a'


def tree_digest(root):
    combined = hashlib.sha256()
    paths = sorted(path for path in root.rglob('*') if path.is_file())
    size = 0
    for path in paths:
        raw = path.read_bytes()
        name = path.relative_to(root).as_posix()
        combined.update(f'{hashlib.sha256(raw).hexdigest()}  {name}\n'.encode())
        size += len(raw)
    return combined.hexdigest(), len(paths), size


def verify_human(root):
    tree, count, size = tree_digest(root)
    assert (tree, count, size) == (HUMAN_TREE_SHA256, HUMAN_FILES, HUMAN_BYTES), (
        'Existing human dataset bytes changed', tree, count, size)
    raw = (root / 'index.json').read_bytes()
    assert hashlib.sha256(raw).hexdigest() == HUMAN_MANIFEST_SHA256
    manifest = json.loads(raw)
    qc = json.loads((root / 'qc.json').read_bytes())
    assert len(manifest['cells']) == len(manifest['totals']) == 25455
    assert len(manifest['genes']) == 16630 and sum(manifest['totals']) == 391376765
    assert len(qc['donors']) == 5 and qc['excluded_without_annotation'] == 0
    return dict(tree_sha256=tree, manifest_sha256=HUMAN_MANIFEST_SHA256,
                files=count, bytes=size, exact_existing_bytes_verified=True)


def restore_artifact(source, target):
    source = Path(source)
    if source.is_dir():
        candidates = list(source.rglob('artifact.tar'))
        assert len(candidates) == 1, 'Expected one downloaded Pages artifact.tar'
        source = candidates[0]
    if zipfile.is_zipfile(source):
        with zipfile.ZipFile(source) as archive:
            assert archive.namelist() == ['artifact.tar']
            tar_path = source.with_suffix('.tar')
            with archive.open('artifact.tar') as inp, tar_path.open('wb') as out:
                shutil.copyfileobj(inp, out)
        source = tar_path
    with tarfile.open(source, 'r:*') as archive:
        for member in archive:
            name = PurePosixPath(member.name)
            assert not name.is_absolute() and '..' not in name.parts
            if name.parts[:2] != ('data', 'human'):
                continue
            if member.isdir():
                continue
            assert member.isfile(), 'Human source artifact contains a non-regular file'
            destination = target.joinpath(*name.parts[2:])
            destination.parent.mkdir(parents=True, exist_ok=True)
            with archive.extractfile(member) as inp, destination.open('wb') as out:
                shutil.copyfileobj(inp, out)


def restore_public(target):
    """Copy original packets verbatim when short-lived Pages artifacts expire."""
    download(HUMAN_URL + '/index.json', target / 'index.json',
             expected_sha256=HUMAN_MANIFEST_SHA256)
    download(HUMAN_URL + '/qc.json', target / 'qc.json')
    download(HUMAN_URL + '/discovery/index.json', target / 'discovery/index.json')
    manifest = json.loads((target / 'index.json').read_bytes())
    discovery = json.loads((target / 'discovery/index.json').read_bytes())
    paths = [f'genes/{j}.bin.gz' for j in range(len(manifest['genes']))]
    for cluster in discovery['clusters']:
        name = cluster['file']
        assert PurePosixPath(name).name == name
        paths.append('discovery/' + name)
    def copy(relative):
        path = target / relative
        if path.is_file():
            return
        path.parent.mkdir(parents=True, exist_ok=True)
        for attempt in range(3):
            try:
                with urlopen(HUMAN_URL + '/' + relative, timeout=60) as response:
                    data = response.read()
                path.write_bytes(data)
                return
            except Exception:
                if attempt == 2:
                    raise
    with ThreadPoolExecutor(max_workers=16) as pool:
        for i, _ in enumerate(pool.map(copy, paths), 1):
            if i % 2000 == 0:
                print(f'Restored {i}/{len(paths)} exact human files', flush=True)


def verify_macaque(root):
    manifest_bytes = (root / 'index.json').read_bytes()
    assert hashlib.sha256(manifest_bytes).hexdigest() == MACAQUE_MANIFEST_SHA256
    manifest = json.loads(manifest_bytes)
    qc = json.loads((root / 'qc.json').read_bytes())
    discovery = json.loads((root / 'discovery/index.json').read_bytes())
    assert manifest['dataset_id'] == qc['dataset_id'] == 'hmba_macaque'
    assert manifest['species'] == qc['species'] == 'macaque'
    assert manifest['study'] == qc['study'] == 'HMBA'
    assert len(manifest['cells']) == len(manifest['totals']) == qc['nuclei'] == 11057
    assert len(manifest['genes']) == qc['genes'] == qc['genes_roundtrip_verified'] == 16630
    assert qc['donors'] == {'QM23.50.003': 6767, 'QM23.50.002': 4290}
    assert qc['libraries'] == {'L8XR_240208_01_B04': 6767, 'L8XR_240118_21_C03': 4290}
    assert qc['excluded_without_annotation'] == 0 and qc['region'] == 'VeP'
    assert sum(manifest['totals']) == qc['counts_sum'] == 103593662
    assert qc['source_release'] == 'releases/20261130/manifest.json'
    assert len(list((root / 'genes').glob('*.bin.gz'))) == 16630
    assert discovery['genes'] == manifest['genes']
    assert sum(cluster['n'] for cluster in discovery['clusters']) == 11057
    assert len(discovery['clusters']) == qc['populations'] == 48
    assert qc['source_clusters'] == 252
    for cell in manifest['cells']:
        assert cell['region'] == 'VeP' and cell['study'] == 'HMBA'
        assert cell['species_scientific_name'] == 'Macaca mulatta'
        assert cell['Class'] == cell['celltype'] and cell['Subclass'] == cell['neuronal_celltype']
        assert cell['Group'] == cell['cluster'] and cell['original_cluster'] and cell['cluster_label']
        assert cell['enrichment_population'] and cell['library']
    return dict(dataset_id='hmba_macaque', species='macaque', verified=True,
                study='HMBA', region='VeP', nuclei=qc['nuclei'], genes=qc['genes'],
                donors=len(qc['donors']), populations=qc['populations'],
                source_release=qc['source_release'], source_version=qc['source_version'],
                license='CC BY-NC 4.0', counts_sum=qc['counts_sum'],
                manifest_sha256=hashlib.sha256((root / 'index.json').read_bytes()).hexdigest())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--human-artifact', type=Path)
    parser.add_argument('--macaque', type=Path, default=Path('staging/hmba_macaque'))
    parser.add_argument('--site', type=Path, default=Path('site'))
    args = parser.parse_args()
    human = args.site / 'data/human'
    human.mkdir(parents=True, exist_ok=True)
    if args.human_artifact:
        restore_artifact(args.human_artifact, human)
    else:
        restore_public(human)
    preservation = verify_human(human)
    target = args.site / 'data/hmba_macaque'
    shutil.copytree(args.macaque, target, dirs_exist_ok=True)
    macaque = verify_macaque(target)
    human_marker = dict(verified=True, study='HMBA', region='VeP', nuclei=25455,
                        genes=16630, donors=5, populations=52,
                        source_release='releases/20261130/manifest.json',
                        license='CC BY-NC 4.0', counts_sum=391376765)
    write_json(args.site / 'data/version.json',
               dict(schema=1, human=human_marker, datasets={'hmba_macaque': macaque}))
    write_json(args.site / 'data/human-preservation.json', preservation, pretty=True)
    (args.site / 'index.html').write_text('''<!doctype html>
<html lang="en"><meta charset="utf-8"><title>VPViz HMBA data</title>
<h1>Human and rhesus macaque ventral pallidum data for VPViz</h1>
<p>25,455 human and 11,057 rhesus macaque nuclei from anatomical VeP dissections.
Both datasets retain the published HMBA taxonomy and embedding and 16,630 aligned genes.</p>
<p>Source: <a href="https://pubmed.ncbi.nlm.nih.gov/41446173/">Cross-species consensus atlas of the primate basal ganglia</a>,
<a href="https://alleninstitute.github.io/abc_atlas_access/descriptions/HMBA-10XMultiome-BG-Cross-Species.html">Allen ABC Atlas</a>, CC BY-NC 4.0.
Raw aligned-gene counts are losslessly converted; normalization uses aligned-gene totals.
Library enrichment differs, so observed cell fractions are not unbiased tissue abundances.</p>
<p><a href="https://kravitzlab.github.io/VPViz/">Open VPViz</a></p></html>''', encoding='utf-8')
    total = sum(path.stat().st_size for path in args.site.rglob('*') if path.is_file())
    assert total < 1_000_000_000, f'Site exceeds GitHub Pages size limit: {total}'
    print(json.dumps(dict(human_preservation=preservation, macaque=macaque,
                          site_bytes=total), indent=2), flush=True)


if __name__ == '__main__':
    main()
