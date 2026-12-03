#!/usr/bin/env python3
"""Independent SO(13) earlier-page relation dimensions for the seventh power."""
from pathlib import Path
import json
from independent_character_check import relation_dimension

rows = {}
for grade, expected in ((0, 0), (1, 0), (2, 3)):
    count, summands = relation_dimension(grade, power=7, colours=13)
    assert count == expected
    rows[str(grade)] = {'multiplicity': count, 'weighted_cycle_summands': summands}
result = {'passed': True, 'group': 'SO(13)', 'power': 7,
          'method': 'Independent actual-cell rim-strip characters; no upstream imports',
          'relation_dimensions': rows,
          'scope': 'Earlier-page quotient completeness; no new third-action evaluation in this script'}
Path(__file__).resolve().with_suffix('.json').write_text(json.dumps(result, indent=2) + '\n')
print(json.dumps(result, indent=2))
