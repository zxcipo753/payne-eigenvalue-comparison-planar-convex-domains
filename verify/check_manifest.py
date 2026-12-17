"""Check the frozen forest tables, or compare a completed verify_proof.py --output run."""
import argparse
import hashlib
import json
from pathlib import Path


MANIFEST = Path(__file__).with_name('block_manifest.json')
SHA256 = 'd9bd91623b9b73654ea3c462414c755712ae5941a101512f7a9022309bc8ae5e'
INPUTS = ('k', 'left', 'right', 'cutoff', 'bins', 'cells', 'mode')
RANGES = {2: (1000, 15000, 70), 4: (1000, 26000, 91), 6: (2500, 40000, 49)}


def check_block(block, reference):
    label = f"k={reference['k']} [{reference['left']},{reference['right']}]"
    if not isinstance(block, dict) or block.keys() != reference.keys():
        raise ValueError(f'{label}: missing or unexpected fields')
    for name, value in block.items():
        if type(value) is not type(reference[name]) or (isinstance(value, int) and value < 0):
            raise ValueError(f'{label}: invalid {name}')
        if name in INPUTS and value != reference[name]:
            raise ValueError(f'{label}: wrong {name}: {value} instead of {reference[name]}')
    roots, leaves = block['roots'], block['leaves']
    splits = leaves+block['excluded']-roots
    if roots != {24: 152, 32: 745, 40: 2883}[block['bins']] or not leaves:
        raise ValueError(f'{label}: wrong root count or no spectral leaves')
    if block['nodes'] != roots+2*splits or not (0 <= block['depth'] <= splits):
        raise ValueError(f'{label}: inconsistent binary forest')
    depth = block['depth']
    limit = {'second': 54, 'sixth': 45}.get(block['mode'], 60)
    if depth > limit or splits > roots*((1 << depth)-1):
        raise ValueError(f'{label}: impossible depth')
    if block['slabs']+block.get('refined', 0)+block.get('fallback', 0) > leaves:
        raise ValueError(f'{label}: inconsistent leaf counts')
    if block['mode'] == 'second' and block['slabs']:
        raise ValueError(f'{label}: no slab shortcut for this mode')
    if block.get('probes', 0) > splits or block.get('fan', 0) > splits:
        raise ValueError(f'{label}: inconsistent fan counts')


def load_reference():
    raw = MANIFEST.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA256:
        raise ValueError('reference manifest SHA-256 mismatch')
    manifest = json.loads(raw)
    blocks = manifest['blocks']
    if len(blocks) != 210 or manifest['factor'] != 100:
        raise ValueError('wrong block count or non-strict factor')
    for index, (start, stop, size) in RANGES.items():
        group = [block for block in blocks if block['k'] == index]
        endpoint = start
        for block in group:
            check_block(block, block)
            if block['left'] != endpoint or block['right'] <= endpoint:
                raise ValueError(f'k={index}: broken cover at {endpoint}')
            endpoint = block['right']
        if endpoint != stop or len(group) != size:
            raise ValueError(f'k={index}: incomplete cover')
        totals = {key: sum(block[key] for block in group)
                  for key in ('roots', 'leaves', 'nodes', 'excluded', 'slabs')}
        totals.update(blocks=size, depth=max(block['depth'] for block in group))
        if index == 2:
            totals['fallback'] = sum(block.get('fallback', 0) for block in group)
        if totals != manifest['totals'][str(index)]:
            raise ValueError(f'k={index}: totals disagree with the reference blocks')
    print('PASS reference manifest: 210 contiguous blocks, forest identities and totals.', flush=True)
    return manifest


def compare(manifest, replay):
    if not isinstance(replay, dict) or replay.get('status') != 'complete' or replay.get('manifest_sha256') != SHA256:
        raise ValueError('not a completed replay of this manifest')
    pending = {(block['k'], block['left']): block for block in manifest['blocks']}
    if not isinstance(replay.get('blocks'), list) or len(replay['blocks']) != len(pending):
        raise ValueError('expected exactly 210 block results')
    differences = []
    for block in replay['blocks']:
        if not isinstance(block, dict):
            raise ValueError('invalid block result')
        key = (block.get('k'), block.get('left'))
        if not all(type(value) is int for value in key) or key not in pending:
            raise ValueError(f'duplicate or unknown block {key}')
        reference = pending.pop(key)
        check_block(block, reference)
        if block != reference:
            changes = ', '.join(f'{name} {value} -> {block[name]}' for name, value in reference.items()
                                if block[name] != value)
            differences.append(f"k={key[0]} [{key[1]},{block['right']}]: {changes}")
    if differences:
        print(*differences, sep='\n')
        print(f'ALTERNATE: completed certified traversal reported; {len(differences)} blocks differ from reference.')
    else:
        print('MATCH: all 210 block reports reproduce the reference statistics exactly.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('replay', nargs='?', type=Path, help='completed JSON report, not a substitute for replay')
    args = parser.parse_args()
    try:
        reference = load_reference()
        if args.replay:
            compare(reference, json.loads(args.replay.read_text()))
        else:
            print('Reference only; no traversal was run or compared.')
    except (OSError, ValueError) as error:
        parser.exit(1, f'FAILED or INCOMPLETE: {error}\n')
