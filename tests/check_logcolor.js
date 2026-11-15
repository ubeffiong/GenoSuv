// Run with node: classifies sample console lines with the page's own functions. Used by tests/test_run_errors.py.
const fs = require('fs');
const html = fs.readFileSync(process.argv[2], 'utf8');
const a = html.indexOf('const LOG_ERR='), b = html.indexOf("let termBuf=");
const esc = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;');
eval(html.slice(a, b) + ';globalThis.logClass=logClass;globalThis.logHtml=logHtml');
const cases = JSON.parse(process.argv[3]);
console.log(JSON.stringify(cases.map(l => [l, logClass(l)])));
