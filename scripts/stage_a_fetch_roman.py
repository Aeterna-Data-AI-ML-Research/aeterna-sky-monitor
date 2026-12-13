"""Offline Stage A acquisition planner. Tile cutout manifests carry header/WCS decisions."""
import argparse
from datetime import datetime
import json
from pathlib import Path

from jsonschema import Draft202012Validator, FormatChecker


SCHEMA = Path(__file__).resolve().parents[1] / 'configs' / 'survey_config.schema.json'


def load_config(path):
    schema = json.loads(SCHEMA.read_text())
    Draft202012Validator.check_schema(schema)
    config = json.loads(Path(path).read_text())
    Draft202012Validator(schema, format_checker=FormatChecker()).validate(config)
    date = config['stage_a_fetch']['date_range_utc']
    if datetime.fromisoformat(date['start']) >= datetime.fromisoformat(date['end']):
        raise ValueError('Stage A requires an increasing UTC date range')
    return config


class DiskBudgetExceeded(ValueError):
    pass


def estimate_tiles(config, records):
    spec = config['stage_a_fetch']
    if not spec['program_ids']:
        raise ValueError('Set the approved MAST program IDs before building a Stage A plan')
    tiles = {tile['tile_id']: 0 for tile in spec['sky_tiles']}
    if len(tiles) != len(spec['sky_tiles']):
        raise ValueError('Duplicate configured tile identities')
    dims = spec['byte_range_cutout']
    per_cutout = dims['width_px'] * dims['height_px'] * dims['bytes_per_pixel'] + dims['metadata_bytes']
    bound = int(spec['max_local_disk_gb'] * 10**9)
    start, end = (datetime.fromisoformat(spec['date_range_utc'][k]) for k in ('start', 'end'))
    admitted = set()
    for entry in records:
        tile = entry['tile_id']
        if tile not in tiles or str(entry['program_id']) not in spec['program_ids']:
            raise ValueError('Stage A row is outside the configured tile/program manifest')
        utc = datetime.fromisoformat(entry['utc'])
        if utc.tzinfo is None or not start <= utc < end or entry['filter'] not in config['filters']:
            raise ValueError('Stage A row is outside configured date/filter coverage')
        if type(entry['header_wcs_overlaps']) is not bool:
            raise ValueError('A header-first WCS verdict is required for every manifest row')
        key = (tile, entry['data_uri'])
        if key in admitted:
            raise ValueError(f'Duplicate Stage A product for tile {tile}')
        admitted.add(key)
        if entry['header_wcs_overlaps']:
            tiles[tile] += per_cutout
    total = sum(tiles.values())
    if total > bound:
        raise DiskBudgetExceeded(f'Cutouts require {total} bytes and exceed max_local_disk_gb ({bound} bytes)')
    return dict(tile_bytes=tiles, estimated_bytes=total, budget_bytes=bound, network_requests=0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    parser.add_argument('--mock-manifest', type=Path, required=True)
    args = parser.parse_args()
    config = load_config(args.config)
    rows = json.loads(args.mock_manifest.read_text())
    print(json.dumps(estimate_tiles(config, rows), indent=2))


if __name__ == '__main__':
    main()
