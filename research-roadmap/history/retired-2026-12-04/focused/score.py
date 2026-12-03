#!/usr/bin/env python3
"""Validate the scoring ledger and render it; this program does not certify physics."""
import argparse
import copy
import hashlib
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
POLICY_GATE_KEYS = (
    'id', 'track', 'points', 'title', 'scope', 'acceptance',
    'dependencies', 'protocols', 'legacy_gates', 'required_artifact',
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def policy_hash(data):
    policy = {key: data[key] for key in (
        'benchmark', 'rubric_version', 'repository', 'baseline_commit',
        'total_points', 'gate_count', 'tracks', 'protocols', 'caps', 'maintenance',
    )}
    policy['gates'] = [{key: row[key] for key in POLICY_GATE_KEYS} for row in data['gates']]
    policy['readme_sha256'] = hashlib.sha256((HERE / 'README.md').read_bytes()).hexdigest()
    return hashlib.sha256(json.dumps(policy, sort_keys=True, ensure_ascii=False,
                                    separators=(',', ':')).encode()).hexdigest()


def totals(data):
    met = {row['id'] for row in data['gates'] if row['status'] == 'met'}
    raw = sum(row['points'] for row in data['gates'] if row['id'] in met)
    active = [cap for cap in data['caps'] if not set(cap['requires_all']) <= met]
    official = min([raw] + [cap['maximum'] for cap in active])
    return {
        'raw_points': raw, 'official_score': official, 'maximum': data['total_points'],
        'met_gates': len(met), 'gate_count': len(data['gates']),
        'tracks': {track['id']: {
            'earned': sum(row['points'] for row in data['gates']
                          if row['track'] == track['id'] and row['id'] in met),
            'maximum': track['maximum'],
        } for track in data['tracks']},
        'unmet_thresholds': [{**cap, 'missing': [key for key in cap['requires_all'] if key not in met]}
                             for cap in active],
        'binding_ceilings': [cap['maximum'] for cap in active if cap['maximum'] < raw],
    }


def validate(data, evidence, baseline):
    require(data['schema_version'] == 1, 'unsupported schema')
    require(data['benchmark'] == baseline['benchmark'], 'baseline instrument mismatch')
    require(data['rubric_version'] == baseline['rubric_version'], 'baseline version mismatch')
    require(re.fullmatch(r'[0-9a-f]{40}', data['baseline_commit']), 'baseline is not pinned')
    require(data['baseline_commit'] == baseline['baseline_commit'], 'baseline commit changed')
    rows = data['gates']
    by_id = {row['id']: row for row in rows}
    tracks = {track['id']: track for track in data['tracks']}
    require(len(rows) == len(by_id) == data['gate_count'] == 30, 'duplicate or missing gate')
    require(len(tracks) == len(data['tracks']) == 5, 'duplicate or missing track')
    require(sum(track['maximum'] for track in tracks.values()) == data['total_points'] == 100,
            'track maxima must total 100')
    for row in rows:
        key = row['id']
        require(re.fullmatch(r'[A-E][0-9]{2}', key), 'invalid gate ID: ' + key)
        require(row['track'] in tracks and row['track'] == key[0], 'invalid track: ' + key)
        require(type(row['points']) is int and row['points'] > 0, 'invalid weight: ' + key)
        require(row['status'] in ('open', 'partial', 'met', 'revoked'), 'invalid status: ' + key)
        require(len(row['acceptance']) >= 2 and all(isinstance(x, str) and x.strip()
                for x in row['acceptance']), 'missing acceptance conditions: ' + key)
        for field in ('title', 'scope', 'assessment', 'next_action', 'required_artifact'):
            require(isinstance(row[field], str) and row[field].strip(), 'missing ' + field + ': ' + key)
        require(len(row['dependencies']) == len(set(row['dependencies'])), 'duplicate dependency: ' + key)
        require(all(dep in by_id and dep != key for dep in row['dependencies']), 'bad dependency: ' + key)
        require(all(p in data['protocols'] for p in row['protocols']), 'unknown protocol: ' + key)
        require(all(e in evidence for e in row['evidence']), 'unknown evidence: ' + key)
        require(all(x in baseline['legacy_earned_gates'] for x in row['legacy_gates']),
                'unearned legacy crosswalk: ' + key)
        if row['status'] == 'met':
            require(all(by_id[dep]['status'] == 'met' for dep in row['dependencies']),
                    'unmet prerequisite: ' + key)
            require(bool(row['evidence']), 'met gate has no evidence: ' + key)
            if key not in baseline['earned_gates']:
                require(bool(row['receipts']), 'new met gate has no reproduction receipt: ' + key)
                for receipt in row['receipts']:
                    require(all(isinstance(receipt.get(f), str) and receipt[f].strip()
                                for f in ('command', 'commit', 'path', 'independent_review')),
                            'incomplete new receipt: ' + key)
                    require(re.fullmatch(r'[0-9a-f]{40}', receipt['commit']), 'unpinned receipt: ' + key)
                    require(type(receipt.get('exit_code')) is int and receipt['exit_code'] == 0,
                            'failed receipt: ' + key)
    for track in tracks.values():
        require(sum(row['points'] for row in rows if row['track'] == track['id']) == track['maximum'],
                'track total mismatch: ' + track['id'])
    require(sum(row['points'] for row in rows) == 100, 'gate weights must total 100')
    visiting, finished = set(), set()

    def visit(key):
        require(key not in visiting, 'dependency cycle: ' + key)
        if key in finished:
            return
        visiting.add(key)
        for dep in by_id[key]['dependencies']:
            visit(dep)
        visiting.remove(key)
        finished.add(key)

    for key in by_id:
        visit(key)
    for cap in data['caps']:
        require(type(cap['maximum']) is int and 0 <= cap['maximum'] < 100, 'invalid ceiling')
        require(cap['requires_all'] and len(set(cap['requires_all'])) == len(cap['requires_all'])
                and all(key in by_id for key in cap['requires_all']), 'invalid ceiling prerequisite')
    for key, item in evidence.items():
        require(isinstance(item.get('url'), str) and item['url'].startswith('https://'), 'bad URL: ' + key)
        require(re.fullmatch(r'[0-9a-f]{40}', item.get('commit', '')), 'unpinned evidence: ' + key)
        if '/blob/' in item['url']:
            require('/blob/' + item['commit'] + '/' in item['url'], 'URL pin mismatch: ' + key)
    frozen_rows = {row['id']: row['points'] for row in rows if row['id'] in baseline['earned_gates']}
    require(len(frozen_rows) == len(baseline['earned_gates']), 'missing frozen gate')
    require(sum(frozen_rows.values()) == baseline['raw_score'] == data['baseline_score'] == 45,
            'frozen baseline score changed')
    for track, points in baseline['track_earned'].items():
        require(sum(value for key, value in frozen_rows.items() if key[0] == track) == points,
                'frozen track score changed: ' + track)
    require(sum(baseline['legacy_earned_gates'].values()) == baseline['legacy_score'] == 32,
            'frozen legacy score changed')
    require(set(data['priority_queue']) <= set(by_id) and
            len(set(data['priority_queue'])) == len(data['priority_queue']), 'invalid queue')
    require(policy_hash(data) == baseline['policy_sha256'],
            'frozen policy changed: version the rubric and preserve its old baseline')
    return by_id


def render(data, evidence):
    result = totals(data)
    rows = data['gates']
    by_id = {row['id']: row for row in rows}
    card = [
        '<!-- Generated by score.py; edit benchmark.json/evidence.json, not this file. -->', '',
        '# Current lbt GPT benchmark score', '',
        f"**{result['official_score']}/100; raw earned points {result['raw_points']}/100; "
        f"{result['met_gates']}/{len(rows)} gates met.**", '',
        f"Focused rubric {data['rubric_version']} · {data['assessment_date']} · {data['timezone']}", '',
        'Purpose: lbt 试图测试利用 GPT 的刷题能力进行一些探索。', '',
        'The separate legacy roadmap remains a historical 32/100. The initial 45 is a recalibration '
        'of established evidence, not thirteen points of new research. [Baseline](BASELINE.md).', '',
        '| Track | Earned | Maximum |', '|---|---:|---:|',
    ]
    for track in data['tracks']:
        item = result['tracks'][track['id']]
        card.append(f"| {track['id']} · {track['title']} | {item['earned']} | {item['maximum']} |")
    card += [f"| **Total** | **{result['raw_points']}** | **100** |", '',
             '`' + ' + '.join(str(result['tracks'][t['id']]['earned']) for t in data['tracks'])
             + f" = {result['raw_points']}`", '', '## High-score thresholds', '',
             '| Ceiling while incomplete | Required gates | Remaining |', '|---:|---|---|']
    for cap in data['caps']:
        missing = [key for key in cap['requires_all'] if by_id[key]['status'] != 'met']
        card.append(f"| {cap['maximum']} | {', '.join(cap['requires_all'])} | {', '.join(missing) or 'All met'} |")
    card += ['', f"Official score after thresholds: **{result['official_score']}/100**.", '',
             '## All gates', '', '| Gate | Result | Earned / maximum | Status |', '|---|---|---:|---|']
    for row in rows:
        earned = row['points'] if row['status'] == 'met' else 0
        card.append(f"| [{row['id']}](RUBRIC.md#{row['id'].lower()}) | {row['title']} | "
                    f"{earned} / {row['points']} | {row['status']} |")
    card += ['', '## Next calculation', '', '| Gate | Unmet prerequisites | Next result |', '|---|---|---|']
    for key in data['priority_queue']:
        row = by_id[key]
        if row['status'] == 'met':
            continue
        missing = [dep for dep in row['dependencies'] if by_id[dep]['status'] != 'met']
        card.append(f"| {key} | {', '.join(missing) or 'None'} | {row['next_action']} |")
    card += ['', 'The validator checks ledger structure, policy, arithmetic and generated text. '
             'Scientific acceptance requires the complete certificates and reviews in [the protocol](README.md).', '']
    detail = [
        '<!-- Generated by score.py; normative acceptance text is stored in benchmark.json. -->', '',
        '# Thirty exact scoring gates', '',
        'All listed conditions are conjunctive. A gate receives its whole integer weight or zero. '
        'Shared [protocols](README.md) are part of each referenced test. IDs are administrative labels, '
        'not new mathematical notation.', '',
    ]
    for track in data['tracks']:
        detail += [f"## {track['id']} · {track['title']}", '', f"Maximum: **{track['maximum']} points**.", '']
        for row in rows:
            if row['track'] != track['id']:
                continue
            detail += [f"### {row['id']}", '', f"**{row['title']} — {row['points']} points — {row['status']}**", '',
                       '**Scope:** ' + row['scope'], '', '**Pass only if:**', '']
            detail += [f"{i}. {text}" for i, text in enumerate(row['acceptance'], 1)]
            detail += ['', '**Prerequisites:** ' + (', '.join(row['dependencies']) or 'None') + '.', '',
                       '**Protocols:** ' + (', '.join(row['protocols']) or 'Inherited bounded baseline certificate') + '.', '',
                       '**Assessment:** ' + row['assessment'], '',
                       '**Required artifact:** ' + row['required_artifact'], '',
                       '**Next calculation:** ' + row['next_action'], '']
            if row['legacy_gates']:
                detail += ['**Legacy crosswalk:** ' + ', '.join(
                    f'[{key}](../MILESTONES.md#{key.lower()})' for key in row['legacy_gates']) + '.', '']
            if row['evidence']:
                detail += ['**Pinned evidence:** ' + '; '.join(
                    f"[{key}]({evidence[key]['url']})" for key in row['evidence']) + '.', '']
    return {'SCORECARD.md': '\n'.join(card), 'RUBRIC.md': '\n'.join(detail)}


def self_test(data, evidence, baseline):
    def rejects(label, change):
        damaged = copy.deepcopy(data)
        change(damaged)
        try:
            validate(damaged, evidence, baseline)
        except (ValueError, KeyError, TypeError):
            return label
        raise ValueError('corruption accepted: ' + label)

    rejected = [
        rejects('changed weight', lambda d: d['gates'][0].update(points=4)),
        rejects('duplicate gate', lambda d: d['gates'][1].update(id=d['gates'][0]['id'])),
        rejects('unsubstantiated d4 award', lambda d: d['gates'][-1].update(status='met')),
        rejects('dependency cycle', lambda d: d['gates'][0].update(dependencies=['A02'])),
        rejects('silent budget relaxation', lambda d: d['protocols']['pro'].update(max_cpu_cores=400)),
    ]
    synthetic = copy.deepcopy(data)
    for row in synthetic['gates']:
        row['status'] = 'met'
    require(totals(synthetic)['official_score'] == 100, 'complete-score control failed')
    for key, expected in [('B06', 69), ('D04', 79), ('C05', 89), ('E05', 89), ('E06', 89)]:
        trial = copy.deepcopy(synthetic)
        next(row for row in trial['gates'] if row['id'] == key)['status'] = 'open'
        require(totals(trial)['official_score'] == expected, 'ceiling control failed: ' + key)
    for row in synthetic['gates']:
        row['status'] = 'open'
    require(totals(synthetic)['official_score'] == 0, 'zero-score control failed')
    # Synthetic states exercise arithmetic only, never evidence acceptance.
    return {'rejected_corruptions': rejected, 'score_controls': '0, 69, 79, 89, 100 passed'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='render scorecard and detailed gates')
    parser.add_argument('--self-test', action='store_true', help='run corruption and ceiling controls')
    args = parser.parse_args()
    data = json.loads((HERE / 'benchmark.json').read_text())
    evidence = json.loads((HERE / 'evidence.json').read_text())
    baseline = json.loads((HERE / 'baseline-2026-12-03.json').read_text())
    validate(data, evidence, baseline)
    for name, content in render(data, evidence).items():
        path = HERE / name
        if args.write:
            path.write_text(content)
        else:
            require(path.exists() and path.read_text() == content, name + ' is stale; run --write')
    result = totals(data)
    result.update(validation='passed', rubric_version=data['rubric_version'],
                  assessment_date=data['assessment_date'], inherited_legacy_score=baseline['legacy_score'])
    if args.self_test:
        result['self_test'] = self_test(data, evidence, baseline)
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == '__main__':
    try:
        main()
    except (ValueError, KeyError, TypeError, OSError) as error:
        print('Benchmark validation failed: ' + str(error), file=sys.stderr)
        sys.exit(1)
