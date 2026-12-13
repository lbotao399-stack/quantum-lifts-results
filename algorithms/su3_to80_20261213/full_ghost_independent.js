// Standalone complete SU3 pure-ghost complex, dotted degree (3,2).
// Different integral colour basis, ordered divided-jet convolution,
// exterior bitmask signs, exact BigInt Bareiss ranks. No producer import.
'use strict';
const fs = require('node:fs');
const path = require('node:path');
const crypto = require('node:crypto');
const assert = require('node:assert/strict');
const output = process.argv[2];
if (!output) throw Error('Usage: node full_ghost_independent.js OUTPUT.json');
const started = process.hrtime.bigint();
const deadline = Date.now() + 295000;
const sha = value => crypto.createHash('sha256').update(value).digest('hex');
const pins = {
  'algorithms/level29_terminal_f4_dual_domain_20261212/complete_ghost_su3.py': '4aee9c62e2ec70f740bb6ef9b634ceffd53e656b39e954dcd275c0e01bf3914e',
  'algorithms/level29_terminal_f4_dual_domain_20261212/next_su3.py': 'abeb3b7633c638ece2e1f6a5a4ade543ce6d6635654e7c1b023abdbe23df0697',
};
for (const [name, expected] of Object.entries(pins)) assert.equal(sha(fs.readFileSync(path.join(__dirname, 'inputs', 'pr18', path.basename(name)))), expected);
const receipt = {
  scope: 'Entire literal pure-ghost complex at dotted degree (3,2), lengths 3,4,5, all colour monomials and both conjugation parities.',
  independent_implementation: 'JavaScript, different integral defining-matrix basis, ordered jet convolution divided by two, exterior bitmask signs, exact BigInt Bareiss elimination.',
  reviewed_producer_sha256: pins,
  reviewed_producer_commit: '1a38a0eeb38870d38415a79ce0645cbd1330f1de',
  reviewed_producer_local_directory: 'inputs/pr18',
  producer_imported: false,
  projection_constructed: false,
  score_change: 0,
};
const guard = () => { if (Date.now() > deadline) throw Error('The five-minute first-run cap was reached'); };
const add = (map, key, value) => {
  const next = (map.get(key) || 0n) + value;
  if (next === 0n) map.delete(key); else map.set(key, next);
};
const equalMaps = (left, right) => left.size === right.size && [...left].every(([key, value]) => right.get(key) === value);
const popcount = value => { let count = 0; for (; value; value &= value - 1n) ++count; return count; };
const bits = value => { const result = []; for (let i = 0; value; ++i, value >>= 1n) if (value & 1n) result.push(i); return result; };
function exterior(left, right) {
  if (left & right) return [0n, 0n];
  let parity = 0;
  for (let value = left; value;) {
    const bit = value & -value; value -= bit;
    parity ^= popcount(right & (bit - 1n)) & 1;
  }
  return [left | right, parity ? -1n : 1n];
}

// Reverse root order; Cartan matrices diag(1,-1,0), diag(0,1,-1).
// The Cartan change from the producer's basis is integral with determinant one.
const roots = [];
for (let row = 2; row >= 0; --row) for (let column = 2; column >= 0; --column) if (row !== column) roots.push([row, column]);
const matrices = roots.map(([row, column]) => { const matrix = Array(9).fill(0); matrix[3 * row + column] = 1; return matrix; });
matrices.push([1,0,0,0,-1,0,0,0,0], [0,0,0,0,1,0,0,0,-1]);
const weights = roots.map(([row, column]) => [0,1,2].map(i => Number(i === row) - Number(i === column)));
weights.push([0,0,0], [0,0,0]);
function multiply(a, b) {
  const result = Array(9).fill(0);
  for (let i = 0; i < 3; ++i) for (let j = 0; j < 3; ++j) for (let k = 0; k < 3; ++k) result[3*i+j] += a[3*i+k] * b[3*k+j];
  return result;
}
const structure = Array.from({length:8}, () => []);
for (let i = 0; i < 8; ++i) for (let j = 0; j < 8; ++j) {
  const a = multiply(matrices[i], matrices[j]);
  const b = multiply(matrices[j], matrices[i]);
  const commutator = a.map((value, index) => value - b[index]);
  assert.equal(commutator[0] + commutator[4] + commutator[8], 0);
  const coordinates = roots.map(([row, column]) => commutator[3*row+column]).concat([commutator[0], -commutator[8]]);
  const reconstructed = Array(9).fill(0);
  coordinates.forEach((value, colour) => matrices[colour].forEach((entry, index) => reconstructed[index] += value * entry));
  assert.deepEqual(reconstructed, commutator);
  coordinates.forEach((value, colour) => {
    if (!value) return;
    assert.deepEqual(weights[colour], weights[i].map((x, k) => x + weights[j][k]));
    structure[colour].push([i, j, BigInt(value)]);
  });
}
const species = [];
for (let degree = 1; degree <= 3; ++degree) for (let plus = 0; plus <= degree; ++plus) {
  const minus = degree - plus;
  if (plus <= 3 && minus <= 2) species.push([plus, minus]);
}
const variableCount = 8 * species.length;
const single = Array.from({length:variableCount}, (_, i) => 1n << BigInt(i));
const rules = Array.from({length:variableCount}, () => new Map());
for (let s = 0; s < species.length; ++s) for (let colour = 0; colour < 8; ++colour) {
  const doubled = new Map();
  for (let first = 0; first < species.length; ++first) for (let second = 0; second < species.length; ++second) {
    if (species[first][0] + species[second][0] !== species[s][0] || species[first][1] + species[second][1] !== species[s][1]) continue;
    for (const [i, j, coefficient] of structure[colour]) {
      const [mask, sign] = exterior(single[8*first+i], single[8*second+j]);
      if (sign) add(doubled, mask, coefficient * sign);
    }
  }
  for (const [mask, coefficient] of doubled) {
    assert.equal(coefficient % 2n, 0n);
    rules[8*s+colour].set(mask, coefficient / 2n);
  }
}

const colourChoices = Array.from({length:6}, () => []);
for (let mask = 0; mask < 256; ++mask) {
  const degree = popcount(BigInt(mask));
  if (degree <= 5) colourChoices[degree].push(BigInt(mask));
}
function makeSpace(length) {
  const profiles = [], occupancy = Array(species.length).fill(0);
  function choose(index, remaining, plus, minus) {
    if (index === species.length) {
      if (!remaining && !plus && !minus) profiles.push(occupancy.slice());
      return;
    }
    const [a,b] = species[index];
    for (let count = 0; count <= Math.min(8, remaining); ++count) {
      if (count*a > plus || count*b > minus) break;
      occupancy[index] = count;
      choose(index+1, remaining-count, plus-count*a, minus-count*b);
    }
    occupancy[index] = 0;
  }
  choose(0, length, 3, 2);
  const monomials = [];
  function fill(profile, index, mask) {
    if (index === species.length) { monomials.push(mask); return; }
    for (const local of colourChoices[profile[index]]) fill(profile, index+1, mask | (local << BigInt(8*index)));
  }
  for (const profile of profiles) fill(profile, 0, 0n);
  monomials.sort((a,b) => a < b ? -1 : a > b ? 1 : 0);
  assert.equal(new Set(monomials).size, monomials.length);
  return {profiles, monomials};
}
function weight(mask) {
  const total = [0,0,0];
  for (const variable of bits(mask)) weights[variable % 8].forEach((value, index) => total[index] += value);
  return total.join(',');
}
function differential(mask) {
  const result = new Map();
  let position = 0;
  for (const variable of bits(mask)) {
    const rest = mask ^ single[variable];
    const leibniz = position++ % 2 ? -1n : 1n;
    for (const [pair, coefficient] of rules[variable]) {
      const [term, sign] = exterior(pair, rest);
      if (sign) add(result, term, leibniz * sign * coefficient);
    }
  }
  return result;
}
function group(monomials) {
  const result = new Map();
  for (const mask of monomials) {
    const key = weight(mask);
    if (!result.has(key)) result.set(key, []);
    result.get(key).push(mask);
  }
  return result;
}

// Exact fraction-free elimination on the entire rectangular matrix.
// Every Bareiss division is asserted integral; no finite-prime inference.
function rationalRank(input) {
  const a = input.map(row => row.slice());
  const rows = a.length, columns = rows ? a[0].length : 0;
  let rank = 0, previous = 1n;
  for (let column = 0; column < columns && rank < rows; ++column) {
    let pivotRow = rank;
    while (pivotRow < rows && a[pivotRow][column] === 0n) ++pivotRow;
    if (pivotRow === rows) continue;
    [a[pivotRow], a[rank]] = [a[rank], a[pivotRow]];
    const pivot = a[rank][column];
    for (let i = rank+1; i < rows; ++i) {
      const multiplier = a[i][column];
      if (multiplier !== 0n || pivot !== previous) {
        for (let j = column+1; j < columns; ++j) {
          const numerator = pivot * a[i][j] - multiplier * a[rank][j];
          assert.equal(numerator % previous, 0n);
          a[i][j] = numerator / previous;
        }
      }
      a[i][column] = 0n;
    }
    previous = pivot;
    ++rank;
    if (rank % 16 === 0) guard();
  }
  return rank;
}
function modularRank(input, prime) {
  const a = input.map(row => row.map(value => Number((value % BigInt(prime) + BigInt(prime)) % BigInt(prime))));
  const rows = a.length, columns = rows ? a[0].length : 0;
  function inverse(value) {
    let power = prime-2, result = 1;
    while (power) { if (power % 2) result = result * value % prime; value = value * value % prime; power = Math.floor(power/2); }
    return result;
  }
  let rank = 0;
  for (let column = 0; column < columns && rank < rows; ++column) {
    let pivot = rank;
    while (pivot < rows && !a[pivot][column]) ++pivot;
    if (pivot === rows) continue;
    [a[pivot], a[rank]] = [a[rank], a[pivot]];
    const inv = inverse(a[rank][column]);
    for (let j = column; j < columns; ++j) a[rank][j] = a[rank][j] * inv % prime;
    for (let i = rank+1; i < rows; ++i) {
      const multiplier = a[i][column];
      if (multiplier) for (let j = column; j < columns; ++j) a[i][j] = (a[i][j] - multiplier * a[rank][j] % prime + prime) % prime;
    }
    ++rank;
  }
  return rank;
}

// Native charge conjugation is minus transpose on every adjoint letter.
const transposeColour = roots.map(([i,j]) => roots.findIndex(([a,b]) => a === j && b === i)).concat([6,7]);
function conjugate(mask) {
  let result = 0n, coefficient = 1n;
  for (const variable of bits(mask)) {
    const target = 8 * Math.floor(variable/8) + transposeColour[variable%8];
    const [next, sign] = exterior(result, single[target]);
    assert.notEqual(sign, 0n);
    result = next; coefficient *= -sign;
  }
  return [result, coefficient];
}

try {
  const spaces = {}, maps = {}, grouped = {};
  for (const length of [3,4,5]) {
    spaces[length] = makeSpace(length);
    grouped[length] = group(spaces[length].monomials);
    maps[length] = new Map(spaces[length].monomials.map(mask => [mask, differential(mask)]));
  }
  const dimensions = [3,4,5].map(length => spaces[length].monomials.length);
  receipt.complete_dimensions = dimensions;
  receipt.species = species;
  receipt.integral_colour_basis = matrices;
  receipt.species_occupancy_profiles = Object.fromEntries([3,4,5].map(length => [length, spaces[length].profiles]));
  assert.deepEqual(dimensions, [2208,4032,1568]);
  console.log(JSON.stringify({stage:'complete spaces', dimensions}));
  let squaredColumns = 0, conjugationColumns = 0;
  const parityCounts = {}, matrixHashes = {};
  for (const length of [3,4,5]) {
    const targetSet = new Set((spaces[length+1] || {monomials:[]}).monomials);
    const hash = crypto.createHash('sha256');
    let trace = 0;
    for (const [mask, column] of maps[length]) {
      for (const term of column.keys()) { assert(targetSet.has(term)); assert.equal(weight(term), weight(mask)); }
      hash.update(`${mask}:${[...column].sort(([a],[b]) => a < b ? -1 : 1).map(([term,value]) => `${term}=${value}`).join(';')}\n`);
      const [partner, sign] = conjugate(mask), [back, signBack] = conjugate(partner);
      assert.equal(back, mask); assert.equal(sign * signBack, 1n);
      if (partner === mask) trace += Number(sign);
      const left = new Map([...maps[length].get(partner)].map(([term,value]) => [term, sign * value]));
      const right = new Map();
      for (const [term,value] of column) { const [image, coefficient] = conjugate(term); add(right,image,coefficient*value); }
      assert(equalMaps(left,right)); ++conjugationColumns;
      if (length < 5) {
        const square = new Map();
        for (const [term,value] of column) for (const [image, coefficient] of maps[length+1].get(term)) add(square,image,value*coefficient);
        assert.equal(square.size,0); ++squaredColumns;
      } else assert.equal(column.size,0);
    }
    matrixHashes[length] = hash.digest('hex');
    parityCounts[length] = {negative:(spaces[length].monomials.length-trace)/2,positive:(spaces[length].monomials.length+trace)/2};
  }
  assert.equal(squaredColumns,6240); assert.equal(conjugationColumns,7808);
  receipt.squared_differential_columns_checked = squaredColumns;
  receipt.conjugation_commutation_columns_checked = conjugationColumns;
  receipt.full_cochain_parity_dimensions = parityCounts;
  receipt.complete_differential_sha256 = matrixHashes;
  console.log(JSON.stringify({stage:'all literal identities', squaredColumns, conjugationColumns}));
  const ranks = {};
  receipt.weight_blocks = {};
  for (const length of [3,4]) {
    ranks[length] = new Map();
    const records = [];
    const keys = [...new Set([...grouped[length].keys(),...grouped[length+1].keys()])].sort();
    for (const key of keys) {
      guard();
      const source = grouped[length].get(key) || [], target = grouped[length+1].get(key) || [];
      const where = new Map(target.map((mask,index) => [mask,index]));
      const matrix = Array.from({length:target.length}, () => Array(source.length).fill(0n));
      source.forEach((mask,column) => { for (const [term,value] of maps[length].get(mask)) matrix[where.get(term)][column] = value; });
      const rank = rationalRank(matrix);
      assert.equal(modularRank(matrix,1000003),rank);
      assert.equal(modularRank(matrix,1000033),rank);
      ranks[length].set(key,rank);
      records.push({weight:key.split(',').map(Number),source_dimension:source.length,target_dimension:target.length,rational_rank:rank});
    }
    receipt.weight_blocks[length] = records;
    const total = [...ranks[length].values()].reduce((a,b) => a+b,0);
    console.log(JSON.stringify({stage:'complete rational map rank',length,rank:total,weight_blocks:records.length}));
    assert.equal(total,length === 3 ? 1881 : 1568);
  }
  const cohomology = [];
  for (const [key, monomials] of [...grouped[4]].sort(([a],[b]) => a.localeCompare(b))) {
    const dimension = monomials.length - (ranks[3].get(key)||0) - (ranks[4].get(key)||0);
    assert(dimension >= 0);
    cohomology.push({weight:key.split(',').map(Number),dimension});
  }
  const character = new Map(cohomology.map(row => [row.weight.join(','),row.dimension]));
  const permutations = [[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
  for (const [key, dimension] of character) {
    const weight = key.split(',').map(Number);
    for (const permutation of permutations) assert.equal(character.get(permutation.map(i=>weight[i]).join(','))||0,dimension);
  }
  const rho = [1,0,-1];
  let singlet = 0;
  for (const permutation of permutations) {
    let inversions = 0;
    for (let i=0;i<3;++i) for (let j=i+1;j<3;++j) if (permutation[i]>permutation[j]) ++inversions;
    const key = rho.map((value,i)=>value-rho[permutation[i]]).join(',');
    singlet += (inversions%2?-1:1) * (character.get(key)||0);
  }
  assert.equal(cohomology.reduce((sum,row)=>sum+row.dimension,0),583);
  assert.equal(singlet,1);
  receipt.cohomology_character = cohomology;
  receipt.cohomology_dimension = 583;
  receipt.singlet_multiplicity = 1;
  receipt.complete_rational_ranks = [1881,1568,0];
  receipt.all_squared_differentials_zero = true;
  receipt.all_conjugation_equations_verified = true;
  receipt.independent_modular_check_primes = [1000003,1000033];
  receipt.complete = true;
} catch (error) {
  receipt.complete = false;
  receipt.error = String(error.stack || error);
  process.exitCode = 1;
}
const usage = process.resourceUsage();
receipt.resources = {elapsed_cap_seconds:300,processor_count:1,elapsed_nanoseconds:Number(process.hrtime.bigint()-started),processor_microseconds:usage.userCPUTime+usage.systemCPUTime,peak_resident_bytes:usage.maxRSS*1024};
receipt.independent_source_sha256 = sha(fs.readFileSync(__filename));
fs.writeFileSync(output,JSON.stringify(receipt,null,2)+'\n');
console.log(JSON.stringify({complete:receipt.complete,dimensions:receipt.complete_dimensions,ranks:receipt.complete_rational_ranks,cohomology_dimension:receipt.cohomology_dimension,singlet_multiplicity:receipt.singlet_multiplicity,resources:receipt.resources,error:receipt.error}));
