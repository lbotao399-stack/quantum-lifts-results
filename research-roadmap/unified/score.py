#!/usr/bin/env python3
"""Validate and render the one active research score; not a physics verifier."""
import argparse
import copy
import hashlib
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
POLICY_FIELDS = ('benchmark', 'rubric_version', 'repository', 'baseline_commit',
                 'total_points', 'gate_count', 'source_test_count', 'tracks',
                 'protocols', 'caps', 'maintenance')
GATE_POLICY_FIELDS = ('id', 'track', 'points', 'title', 'scope', 'source_tests', 'dependencies')


def require(condition, message):
    if not condition:
        raise ValueError(message)


def policy_hash(data, tests, mapping):
    policy = {key: data[key] for key in POLICY_FIELDS}
    policy['gates'] = [{key: row[key] for key in GATE_POLICY_FIELDS} for row in data['gates']]
    policy['source_tests'] = tests
    policy['source_mapping'] = mapping
    policy['readme_sha256'] = hashlib.sha256((HERE / 'README.md').read_bytes()).hexdigest()
    return hashlib.sha256(json.dumps(policy, sort_keys=True, ensure_ascii=False,
                                    separators=(',', ':')).encode()).hexdigest()


def totals(data, baseline):
    met = {row['id'] for row in data['gates'] if row['status'] == 'met'}
    raw = sum(row['points'] for row in data['gates'] if row['id'] in met)
    active = [cap for cap in data['caps'] if not set(cap['requires_all']) <= met]
    official = min([raw] + [cap['maximum'] for cap in active])
    return {
        'official_score': official, 'raw_points': raw, 'maximum': data['total_points'],
        'met_gates': len(met), 'gate_count': len(data['gates']),
        'new_research_points': sum(row['points'] for row in data['gates']
                                   if row['id'] in met and row['id'] not in baseline['earned_gates']),
        'net_official_change_from_baseline': official - baseline['official_score'],
        'tracks': {track['id']: {
            'earned': sum(row['points'] for row in data['gates']
                          if row['track'] == track['id'] and row['id'] in met),
            'maximum': track['maximum'],
        } for track in data['tracks']},
        'unmet_thresholds': [{**cap, 'missing': [key for key in cap['requires_all'] if key not in met]}
                             for cap in active],
    }


def validate(data, tests, mapping, evidence, baseline):
    require(data['schema_version'] == 1, 'unsupported schema')
    require(data['benchmark'] == baseline['benchmark'], 'baseline instrument mismatch')
    require(data['rubric_version'] == baseline['rubric_version'], 'baseline version mismatch')
    require(re.fullmatch(r'[0-9a-f]{40}', data['baseline_commit']), 'baseline is not pinned')
    require(data['baseline_commit'] == baseline['baseline_commit'], 'baseline commit changed')
    rows = data['gates']
    by_id = {row['id']: row for row in rows}
    tracks = {track['id']: track for track in data['tracks']}
    require(len(rows) == len(by_id) == data['gate_count'] == 67, 'duplicate or missing gate')
    require(len(tracks) == len(data['tracks']) == 7, 'duplicate or missing track')
    require(sum(track['maximum'] for track in tracks.values()) == data['total_points'] == 100,
            'track maxima must total 100')
    require(len(tests) == len(mapping) == data['source_test_count'] == 90,
            'missing original source test')
    require(set(mapping) == set(tests), 'mapping/source-test mismatch')
    require(set(mapping.values()) == set(by_id), 'unmapped scored gate')
    assigned = [source for row in rows for source in row['source_tests']]
    require(len(assigned) == len(set(assigned)) == 90 and set(assigned) == set(tests),
            'source test lost or double counted')
    for source, test in tests.items():
        require(re.fullmatch(r'[FL]-[A-G][0-9]{2}', source), 'invalid source ID')
        require(source[2:] == test['original_id'], 'changed source identity: ' + source)
        require(test['source_commit'] == data['baseline_commit'], 'source snapshot changed')
        require('/blob/' + test['source_commit'] + '/' + test['source_path'] ==
                test['source_url'].split('quantum-lifts-results', 1)[1], 'source URL pin mismatch')
        require(len(test['acceptance']) >= 2 and all(isinstance(x, str) and x.strip()
                for x in test['acceptance']), 'missing original acceptance: ' + source)
        for field in ('title', 'scope', 'required_artifact'):
            require(isinstance(test[field], str) and test[field].strip(), 'missing source ' + field)
        origin = source[:2]
        for dependency in test['original_dependencies']:
            other = origin + dependency
            require(other in tests, 'missing source prerequisite: ' + other)
            if mapping[other] != mapping[source]:
                require(mapping[other] in by_id[mapping[source]]['dependencies'],
                        'original prerequisite dropped: ' + source + ' -> ' + other)
    for row in rows:
        key = row['id']
        require(re.fullmatch(r'[FL]-[A-G][0-9]{2}', key), 'invalid gate ID: ' + key)
        require(row['track'] in tracks, 'invalid track: ' + key)
        require(type(row['points']) is int and row['points'] > 0, 'invalid weight: ' + key)
        require(row['status'] in ('open', 'partial', 'met', 'revoked'), 'invalid status: ' + key)
        require(all(mapping[x] == key for x in row['source_tests']), 'wrong destination: ' + key)
        for field in ('title', 'scope', 'assessment', 'next_action'):
            require(isinstance(row[field], str) and row[field].strip(), 'missing ' + field + ': ' + key)
        require(len(row['dependencies']) == len(set(row['dependencies'])), 'duplicate prerequisite')
        require(all(d in by_id and d != key for d in row['dependencies']), 'bad prerequisite: ' + key)
        require(all(e in evidence for e in row['evidence']), 'unknown evidence: ' + key)
        if row['status'] == 'met':
            require(all(by_id[d]['status'] == 'met' for d in row['dependencies']),
                    'unmet prerequisite: ' + key)
            require(bool(row['evidence']), 'met gate has no evidence: ' + key)
            if key not in baseline['earned_gates']:
                require(bool(row['receipts']), 'new gate has no receipt: ' + key)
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
    require(sum(row['points'] for row in rows) == 100, 'weights must total 100')
    visiting, finished = set(), set()

    def visit(key):
        require(key not in visiting, 'prerequisite cycle: ' + key)
        if key in finished:
            return
        visiting.add(key)
        for dependency in by_id[key]['dependencies']:
            visit(dependency)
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
        if re.fullmatch(r'https://arxiv\.org/abs/[0-9]{4}\.[0-9]{4,5}v[1-9][0-9]*', item['url']):
            # A fixed arXiv version is an immutable contextual source, not a Git commit.
            continue
        require(re.fullmatch(r'[0-9a-f]{40}', item.get('commit', '')), 'unpinned evidence: ' + key)
        if '/blob/' in item['url']:
            require('/blob/' + item['commit'] + '/' in item['url'], 'URL pin mismatch: ' + key)
    require(all(key in by_id and by_id[key]['points'] == weight
                for key, weight in baseline['earned_gates'].items()), 'baseline weights changed')
    require(sum(baseline['earned_gates'].values()) == baseline['raw_score'] ==
            baseline['official_score'] == data['baseline_score'] == 45, 'baseline changed')
    require(baseline['research_points_awarded_by_merge'] == 0, 'merge cannot earn research points')
    for track, points in baseline['track_earned'].items():
        require(sum(weight for key, weight in baseline['earned_gates'].items()
                    if by_id[key]['track'] == track) == points, 'baseline track changed')
    require(set(data['priority_queue']) <= set(by_id) and
            len(set(data['priority_queue'])) == len(data['priority_queue']), 'invalid priority queue')
    require(policy_hash(data, tests, mapping) == baseline['policy_sha256'],
            'frozen policy/source tests changed; create a new version and preserve this baseline')


def render(data, tests, mapping, evidence, baseline):
    result = totals(data, baseline)
    by_id = {row['id']: row for row in data['gates']}
    card = [
        '<!-- Generated by unified/score.py. This is the sole live score. -->', '',
        '# Current unified research score', '',
        f"**{result['official_score']}/100**; raw earned points **{result['raw_points']}/100**; "
        f"**{result['met_gates']}/{data['gate_count']}** gates met.", '',
        f"Rubric {data['rubric_version']} · {data['assessment_date']} · {data['timezone']}", '',
        'lbt 试图测试利用 GPT 的刷题能力进行一些探索。', '',
        f"New scientific gate points after the merger: **{result['new_research_points']}**. "
        f"Net official change from the fixed baseline: **{result['net_official_change_from_baseline']:+d}**.", '',
        'The merger itself earned zero points. Older rubrics are retired histories, not additional current scores.', '',
        '| Area | Earned | Maximum |', '|---|---:|---:|',
    ]
    for track in data['tracks']:
        item = result['tracks'][track['id']]
        card.append(f"| {track['id']} · {track['title']} | {item['earned']} | {item['maximum']} |")
    card += [f"| **Total** | **{result['raw_points']}** | **100** |", '',
             '## High-score thresholds', '', '| Ceiling while incomplete | Required gates | Remaining |',
             '|---:|---|---|']
    for cap in data['caps']:
        missing = [key for key in cap['requires_all'] if by_id[key]['status'] != 'met']
        card.append(f"| {cap['maximum']} | {', '.join(cap['requires_all'])} | {', '.join(missing) or 'All met'} |")
    card += ['', '## All scored gates', '', '| Gate | Result | Earned / maximum | Status |', '|---|---|---:|---|']
    for row in data['gates']:
        earned = row['points'] if row['status'] == 'met' else 0
        card.append(f"| [{row['id']}](MILESTONES.md#{row['id'].lower()}) | {row['title']} | "
                    f"{earned} / {row['points']} | {row['status']} |")
    card += ['', '## Next calculations', '', '| Gate | Unmet prerequisites | Required next result |', '|---|---|---|']
    for key in data['priority_queue']:
        row = by_id[key]
        if row['status'] == 'met':
            continue
        missing = [d for d in row['dependencies'] if by_id[d]['status'] != 'met']
        card.append(f"| {key} | {', '.join(missing) or 'None'} | {row['next_action']} |")
    card += ['', 'Validation covers policy, source-test preservation, mapping, dependencies, arithmetic and generated '
             'text. It does not certify the mathematics. [Scientific protocol](README.md).', '']
    detail = ['<!-- Generated by unified/score.py; edit the active ledger, not this file. -->', '',
              '# Unified scientific milestones', '',
              'Every source test under a scored gate is conjunctive. All acceptance text, scope and required '
              'artifacts below are reproduced verbatim from the retired source rubrics. Prefixes are administrative.', '']
    for track in data['tracks']:
        detail += [f"## {track['id']} · {track['title']}", '', f"Maximum: **{track['maximum']} points**.", '']
        for row in data['gates']:
            if row['track'] != track['id']:
                continue
            detail += [f"### {row['id']}", '',
                       f"**{row['title']} — {row['points']} points — {row['status']}**", '',
                       '**Scored prerequisites:** ' + (', '.join(row['dependencies']) or 'None') + '.', '',
                       '**Assessment:** ' + row['assessment'], '',
                       '**Next calculation:** ' + row['next_action'], '']
            for source in row['source_tests']:
                test = tests[source]
                detail += [f"#### Source test {source}", '', '**Scope:** ' + test['scope'], '',
                           '**All acceptance conditions:**', '']
                detail += [f'{i}. {line}' for i, line in enumerate(test['acceptance'], 1)]
                detail += ['', '**Required artifact:** ' + test['required_artifact'], '',
                           '**Original prerequisites:** ' + (', '.join(test['original_dependencies']) or 'None') + '.', '',
                           '**Original protocols:** ' + (', '.join(test['protocols']) or 'Pinned source scientific protocol') + '.', '',
                           f"[Immutable original test]({test['source_url']}).", '']
            if row['evidence']:
                detail += ['**Pinned evidence:** ' + '; '.join(
                    f"[{key}]({evidence[key]['url']})" for key in row['evidence']) + '.', '']
    crosswalk = ['<!-- Generated by unified/score.py. -->', '', '# Complete source-test mapping', '',
                 'Ninety original tests map to sixty-seven scored gates. Every original test appears exactly once. '
                 'Weights below belong only to the scored destination and are never added once per source test.', '',
                 '| Retired source test | Sole scored destination | Destination weight | Original scientific test |',
                 '|---|---|---:|---|']
    for source in sorted(mapping):
        destination = mapping[source]
        crosswalk.append(f"| {source} | [{destination}](MILESTONES.md#{destination.lower()}) | "
                         f"{by_id[destination]['points']} | {tests[source]['title']} |")
    crosswalk += ['', 'The immutable baseline credits eighteen scored gates for forty-five points. '
                  'The scientific status of every inherited test is unchanged by this merger.', '']
    return {'SCORECARD.md': '\n'.join(card), 'MILESTONES.md': '\n'.join(detail),
            'MAPPING.md': '\n'.join(crosswalk)}


def self_test(data, tests, mapping, evidence, baseline):
    def rejects(label, change):
        damaged = copy.deepcopy(data)
        change(damaged)
        try:
            validate(damaged, tests, mapping, evidence, baseline)
        except (ValueError, KeyError, TypeError):
            return label
        raise ValueError('corruption accepted: ' + label)

    rejected = [
        rejects('changed weight', lambda d: d['gates'][0].update(points=99)),
        rejects('duplicate gate', lambda d: d['gates'][1].update(id=d['gates'][0]['id'])),
        # Once d4 has a certificate, setting its status alone is a no-op.
        # Remove the evidence of execution only on the damaged test copy.
        rejects('unsubstantiated d4 award', lambda d: next(x for x in d['gates'] if x['id']=='F-E06').update(status='met', receipts=[])),
        rejects('lost original test', lambda d: d['gates'][0]['source_tests'].pop()),
        rejects('silent budget relaxation', lambda d: d['protocols']['focused']['pro'].update(max_cpu_cores=400)),
        rejects('prerequisite cycle', lambda d: d['gates'][0].update(dependencies=['F-A02'])),
    ]
    synthetic = copy.deepcopy(data)
    for row in synthetic['gates']:
        row['status'] = 'met'
    require(totals(synthetic, baseline)['official_score'] == 100, 'full-score control failed')
    for key, expected in [('F-B06',69),('F-D04',79),('F-C05',89),('F-E05',89),('F-E06',89)]:
        trial = copy.deepcopy(synthetic)
        next(row for row in trial['gates'] if row['id']==key)['status'] = 'open'
        require(totals(trial, baseline)['official_score'] == expected, 'ceiling control failed: ' + key)
    for row in synthetic['gates']:
        row['status'] = 'open'
    require(totals(synthetic, baseline)['official_score'] == 0, 'zero-score control failed')
    # Synthetic statuses test arithmetic only; they do not assert scientific acceptance.
    return {'rejected_corruptions':rejected, 'score_controls':'0, 69, 79, 89, 100 passed'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--self-test', action='store_true')
    args = parser.parse_args()
    data = json.loads((HERE/'milestones.json').read_text())
    tests = json.loads((HERE/'source-tests.json').read_text())
    mapping = json.loads((HERE/'source-mapping.json').read_text())
    evidence = json.loads((HERE/'evidence.json').read_text())
    baseline = json.loads((HERE/'baseline-2026-12-04.json').read_text())
    validate(data, tests, mapping, evidence, baseline)
    for name, content in render(data, tests, mapping, evidence, baseline).items():
        path = HERE/name
        if args.write:
            path.write_text(content)
        else:
            require(path.exists() and path.read_text()==content, name+' is stale; run --write')
    result = totals(data, baseline)
    result.update(validation='passed', rubric_version=data['rubric_version'],
                  assessment_date=data['assessment_date'])
    if args.self_test:
        result['self_test'] = self_test(data, tests, mapping, evidence, baseline)
    print(json.dumps(result,indent=2,ensure_ascii=False))


if __name__=='__main__':
    try:
        main()
    except (ValueError,KeyError,TypeError,OSError,IndexError) as error:
        print('Unified score validation failed: '+str(error),file=sys.stderr)
        sys.exit(1)
