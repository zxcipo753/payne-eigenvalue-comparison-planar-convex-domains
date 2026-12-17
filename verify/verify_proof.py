"""Replay the manuscript certificates and their independent audits, with no exploratory data."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile

from check_manifest import INPUTS, SHA256, check_block, compare, load_reference
from verify_central import BUILD_FLAGS, build, count, cutoff


ROOT = Path(__file__).resolve().parent
AUDITS = ('ellipse_radial', 'compact', 'assembly', 'aspect_width', 'ellipses', 'contacts',
          'pressure', 'ellipse_asymptotic', 'ellipse_forms', 'moments', 'fan', 'slab')


def audit(name):
    command = [sys.executable, '-B', f'verify_{name}.py']
    if name == 'ellipse_radial':
        command.extend(['--jobs', '4'])
    subprocess.run(command, cwd=ROOT, check=True)


def check_thresholds(manifest):
    for block in manifest['blocks']:
        level = cutoff(block['left'], block['k'], manifest['factor'])
        if level != block['cutoff']:
            raise ValueError(f"wrong initial threshold at k={block['k']}, left={block['left']}")
    for index, start, degree in ((2, 15, 38), (4, 26, 40), (6, 40, 40)):
        if count(Fraction(start), Fraction(309, 100), False, degree) <= index:
            raise ValueError(f'failed terminal half-line at k={index}')
    print('PASS 210 strict left-end thresholds and three terminal half-lines.', flush=True)


def parse_result(line, block):
    fields = line.split()
    central = isinstance(block['mode'], int)
    tag, value = ('grid', block['bins']) if central else ('cutoff', block['cutoff'])
    if fields[:5] != ['PASS', str(block['left']), str(block['right']), tag, str(value)]:
        raise ValueError(f"missing or wrong result for k={block['k']}, left={block['left']}: {line!r}")
    names = fields[5::2]
    if len(names) != len(fields[6::2]) or len(set(names)) != len(names):
        raise ValueError(f'malformed result: {line}')
    stats = dict(zip(names, map(int, fields[6::2])))
    expected = block.keys()-set(INPUTS)-{'excluded'}
    if central:
        expected.remove('nodes')
    if block['mode'] == 'second':
        expected.remove('slabs')
    if stats.keys() != expected | {'discarded'}:
        raise ValueError(f'unexpected counters: {line}')
    stats['excluded'] = stats.pop('discarded')
    if central:
        stats['nodes'] = 2*(stats['leaves']+stats['excluded'])-stats['roots']
    if block['mode'] == 'second':
        stats['slabs'] = 0
    result = {name: block[name] for name in INPUTS}
    result.update(stats)
    check_block(result, block)
    return result


def traverse(executable, blocks, factor):
    results = []
    with subprocess.Popen([str(executable)], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True) as process:
        for block in blocks:
            request = [block[name] for name in ('left', 'right', 'cutoff', 'bins', 'cells')]
            if isinstance(block['mode'], int):
                request.extend([block['k'], factor, block['mode']])
            print(*request, file=process.stdin, flush=True)
            line = process.stdout.readline().strip()
            results.append(parse_result(line, block))
            print(f"k={block['k']}", line, flush=True)
        process.stdin.close()
        footer = process.stdout.read().split()
        if process.wait() != 0 or footer != ['BLOCKS', str(len(blocks))]:
            raise ValueError(f'{executable.name}: failed traversal or wrong completion count')
    return results


def replay(manifest):
    environment = dict(compiler=subprocess.check_output(['c++', '--version'], text=True).splitlines()[0],
                       architecture=platform.machine(), python=platform.python_version(), flags=list(BUILD_FLAGS))
    groups = {}
    for block in manifest['blocks']:
        source = manifest['dispatch'][str(block['mode'])]
        groups.setdefault(source, []).append(block)
    results = []
    with tempfile.TemporaryDirectory() as directory:
        for source, blocks in groups.items():
            print('Running', source, 'on', len(blocks), 'blocks', flush=True)
            exe = Path(directory) / Path(source).stem
            build(ROOT, exe, source)
            results.extend(traverse(exe, blocks, manifest['factor']))
    return {'manifest_sha256': SHA256, 'environment': environment, 'blocks': results, 'status': 'complete'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument('--quick', action='store_true', help='run all audits and threshold checks but no forests')
    options.add_argument('--output', type=Path, help='save a successful full replay for check_manifest.py')
    args = parser.parse_args()
    if not __debug__:
        parser.error('use Python without -O or PYTHONOPTIMIZE')
    if args.output and (args.output.exists() or not args.output.parent.is_dir()):
        parser.error('choose a new output file in an existing directory')
    os.environ['OMP_NUM_THREADS'] = '1'
    manifest = load_reference()
    if list(BUILD_FLAGS) != manifest['flags']:
        raise ValueError('compiler options differ from the pinned build')
    with ThreadPoolExecutor(max_workers=5) as pool:
        checks = [pool.submit(audit, name) for name in AUDITS]
        check_thresholds(manifest)
        for check in checks:
            check.result()
    if args.quick:
        print('PASS quick checks only. No convex forests were traversed; this is not a full certificate.')
        return
    report = replay(manifest)
    compare(manifest, report)
    if args.output:
        with args.output.open('x') as output:
            json.dump(report, output, indent=2)
            output.write('\n')
    print('PASS complete finite replay. The analytic arguments are not automated.')


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        sys.exit(f'FAILED or INCOMPLETE: {error}')
