const fs = require('fs');
const vm = require('vm');
const path = require('path');
const root = __dirname;
const [nativeDirectory, inputPath, outputPath] = process.argv.slice(2);
if (!nativeDirectory || !inputPath || !outputPath) throw Error('Usage: node check_dual_bridge.js NATIVE_DIRECTORY INPUT_JSON OUTPUT_JSON');
const original = fs.readFileSync(path.join(nativeDirectory, 'inert-bank-streaming.mjs'), 'utf8');
const {soN64, soTail8} = vm.runInNewContext(original.split('const fs=require(')[0] + '\n({soN64,soTail8})');
const inputs = JSON.parse(fs.readFileSync(inputPath,'utf8'));
const rows = [];
const ratios = new Set();
let zeros = 0;
for (const [word, value] of inputs) {
    const native = word.map(trace => trace.map(i => 'ABC+-'[i]).join(''));
    const raw = soN64(native, 13);
    if (!Number.isSafeInteger(raw)) throw Error('Nonexact local arithmetic');
    const [numerator, denominator='1'] = value.split('/');
    const lhs = BigInt(raw) * BigInt(denominator);
    const rhs = BigInt(numerator);
    if (rhs === 0n) {
        if (lhs !== 0n) throw Error('Nonzero score outside Codex support');
        zeros++;
        rows.push({word:native,codexSecond:value,dotN64:String(raw)});
        continue;
    }
    if (lhs % rhs !== 0n) throw Error('Nonintegral ratio');
    ratios.add(String(lhs/rhs));
    rows.push({word:native, codexSecond:value, dotN64:String(raw), ratio:String(lhs/rhs)});
}
const receipt={
    group:'SO(13)', power:7,
    codexSource:'second.json.gz cases[13].dual.scores',
    compared_full_inverse_support:rows.length,
    compared_nonzero_scores:rows.length-zeros,
    compared_zero_scores:zeros,
    ratios:[...ratios],
    rows,
    scope:'Tests all432 complete native predecessor words, including181 zero scores; inverse-support argument covers all remaining zero columns.'
};
if (ratios.size !== 1 || !ratios.has('16')) throw Error('Wrong kernel convention bridge');
fs.writeFileSync(outputPath,JSON.stringify(receipt,null,2)+'\n');
console.log(JSON.stringify({compared:rows.length,zeros,ratios:[...ratios]}));
