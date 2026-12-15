"""Frozen M13 exposure-set checks shared by download and analysis paths."""

import hashlib
from pathlib import Path

from progress import load_json


EPOCH = 'CAR-912.2'
N_EXPOSURES = 12
FROZEN_MANIFEST_SHA256 = 'd8d97899437a3e436a6ea5fc0eadb29b9e79d661541808bcdd351ce3f2616539'


def check_manifest(rows, detector):
    keys = {row['uid'] for row in rows}
    if len(rows)!=N_EXPOSURES or len(keys)!=N_EXPOSURES or any(
            row['epoch']!=EPOCH or row['detector']!=detector or not row['visit'].startswith('01055')
            or row['path']!=f'm13-f146/r{row["visit"]}_{row["exposure"]:04d}_{detector.lower()}_f146_cal.asdf'
            for row in rows):
        raise ValueError('Require exactly 12 unique F146 exposures on one M13 detector and epoch')


def manifest_digest(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def check_frozen_manifest(path):
    digest = manifest_digest(path)
    if digest != FROZEN_MANIFEST_SHA256:
        raise ValueError(
            f'M13 manifest SHA-256 {digest} does not match the frozen digest {FROZEN_MANIFEST_SHA256}')
    return digest


def verify_exposure_checksums(data, rows):
    for row in rows:
        expected = row.get('sha256')
        if not expected:
            raise ValueError(f'M13 exposure {row.get("uid")} is missing a SHA-256')
        path = Path(data) / row['path']
        with path.open('rb') as stream:
            actual = hashlib.file_digest(stream, 'sha256').hexdigest()
        if actual != expected:
            raise ValueError(f'M13 checksum mismatch for {row["uid"]}')


def verify_archived_sample(data, detector='WFI14'):
    manifest = Path(data) / 'm13-f146/manifest.json'
    check_frozen_manifest(manifest)
    visits = load_json(manifest)
    check_manifest(visits, detector)
    verify_exposure_checksums(data, visits)
    return visits
