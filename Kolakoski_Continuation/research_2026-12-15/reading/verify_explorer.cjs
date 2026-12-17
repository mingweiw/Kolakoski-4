// Run with Node 18 or later after building the offline HTML file.
"use strict";
const fs = require("fs"), zlib = require("zlib"), path = require("path");
const assert = require("node:assert/strict");
const load = require("./explorer_worker.js");
const data = name => fs.readFileSync(path.join(__dirname,"..","data",name));
const page = fs.readFileSync(path.join(__dirname, "explorer.html"), "utf8");
const b64 = page.match(/<script id="binary"[^>]*>([^<]+)<\/script>/)[1];
const packed = Buffer.from(b64, "base64");
const digest = require("node:crypto").createHash("sha256").update(packed).digest("hex");
assert.ok(page.includes('!== "' + digest + '"'));
const payload = packed.buffer.slice(packed.byteOffset, packed.byteOffset+packed.length);
const binary = load.unpack(payload);
assert.ok(Buffer.from(binary).equals(data("word_index_four.bin")));
assert.throws(() => load.unpack(payload.slice(0, 100)));
const index = load(binary);
assert.equal(index.cap,159402716181288305n);
assert.equal(index.rankEnd,106268517595804416n);
assert.equal(index.cut(369466877997),106268477438019581n);
assert.equal(index.cut(554200289000),index.cap);
assert.equal(index.sum(106268477438019581n),index.cap);
assert.equal(index.sum(index.rankEnd),159402776417966067n);
const tail = index.digits(index.cap-64n,64);
assert.equal(tail.text,"1212212112112212112122112112122121122122112122122112112122121122");
trace(tail,index.cap-64n,63);
console.log("Restored the complete four-pass directory and checked its last sum and digit.");
const million = zlib.gunzipSync(data("million.txt.gz")).toString();
const start = 31518785095253056n;
const sample = index.digits(start, 1000000);
assert.equal(sample.text.length, million.length);
assert.ok(sample.text === million);
assert.equal(index.cut(109582353884),31518785095396135n);
assert.equal(index.cut(109582353885),31518785095886695n);
assert.equal(index.cut(109582353887),31518785096352258n);
assert.equal(index.cut(109582353888),31518785096545294n);
assert.equal(index.cut(246311269787),70845651614717477n);
assert.ok(index.cap >= 70845651614717477n && index.rankEnd >= 47230494661677654n);
assert.equal(index.digits(70845651614717413n,64).text,
             "1121122121121122122121121221121122122121122122112122122112112122");
const pairStart = 47514301592537277n;
const pair = index.digits(pairStart,3332584);
assert.equal(require("node:crypto").createHash("sha256").update(pair.text+"\n").digest("hex"),
             "77c23d7c03c0445bb28900026b24d3fc40490aa60cda40cabaadcafec892e57a");
assert.ok(pair.text.slice(0,44279) === pair.text.slice(3288305));
assert.ok(pair.text.slice(0,44279) === index.digits(0n,44279).text);
trace(pair,pairStart,0);
trace(pair,pairStart,3288305);
trace(pair,pairStart,3332583);
const farStart = 58482253374161489n;
const longer = index.digits(farStart,6524980);
assert.equal(require("node:crypto").createHash("sha256").update(longer.text+"\n").digest("hex"),
             "c596d04ba51ab33a26fb2bc0f2f2639c70ab1c9903f75ae1a589226848002b5a");
assert.ok(longer.text.slice(0,66430) === longer.text.slice(6458550));
assert.ok(longer.text.slice(0,66430) === index.digits(0n,66430).text);
for (const i of [0,66429,6458550,6524979]) trace(longer,farStart,i);
const last = index.digits(31518785094838560n,1625200);
assert.equal(require("node:crypto").createHash("sha256").update(last.text).digest("hex"),
             "8b63a6c1a66b969e9d01021699edeb80bf3da7cd1f2f8883431359a0d72c8a3d");
trace(last,31518785094838560n,1625199);
assert.equal(index.sum(18014398509481984n),27021597772227242n);
assert.equal(index.sum(9007199254740992n),13510798885273016n);
assert.equal(index.sum(21012537312081567n),31518805974265904n);
assert.equal(index.sum(31518785096545294n),47278177655121701n);
assert.equal(index.sum(36028797018963968n),54043195539547984n);
assert.equal(index.sum(47230494661677654n),70845742010503688n);
const lifted = data("word_index_long.bin");
const two = load(lifted.buffer.slice(lifted.byteOffset,lifted.byteOffset+lifted.length));
assert.equal(two.cap,70845651614717477n);
assert.equal(two.rankEnd,47230494661677654n);
assert.equal(two.sum(two.rankEnd),70845742010503688n);
const old = data("word_index.bin");
const prior = load(old.buffer.slice(old.byteOffset,old.byteOffset+old.length));
assert.equal(prior.cap,31518785096545294n);
assert.equal(prior.sum(prior.rankEnd),31518805974265904n);
assert.equal(index.sum(2n*3n**33n),16677181707209365n);
assert.equal(index.digits(9377242n,12).text,"122112122122");
assert.equal(index.digits(109582353885n,5).text,"11221");
assert.throws(() => index.sum(index.rankEnd+1n));
assert.throws(() => index.digits(index.cap,1));
assert.throws(() => index.digits(-1n,2));
function trace(block, start, i) {
  const x = start+BigInt(i);
  const {levels}=index.path(block.tiles,x);
  assert.equal(levels.length,32);
  assert.equal(levels[31].seed,Number(block.text[i]));
  for (const [j,record] of levels.entries()) {
    assert.equal(record.h,31-j);
    const a=record.start,b=a+BigInt(record.n);
    assert.ok(a<=x && x<b);
    if (j) {
      const outer=levels[j-1];
      assert.ok(outer.start<=a && outer.start+BigInt(outer.n)>=b);
      assert.equal(outer.part===0,outer.seed===1);
      assert.equal(outer.part===2,outer.start<a);
    }
  }
}
for(let i=0; i<sample.text.length; i+=3697) trace(sample,start,i);
trace(sample,start,999999);
const plain = Buffer.alloc(1000000);
plain[0]=plain[1]=50;
for(let p=2,r=1;p<plain.length;r++) {
  const c=50-(r%2);
  plain[p++]=c;
  if(plain[r]===50) plain[p++]=c;
}
const first=index.digits(0n,plain.length);
assert.ok(first.text===plain.toString());
let sum=0;
for (let i=0;i<plain.length;++i) {
  if (!(i%8191)) {
    assert.equal(index.sum(BigInt(i)),BigInt(sum));
    trace(first,0n,i);
  }
  sum+=plain[i]-48;
}
assert.equal(index.sum(BigInt(plain.length)),BigInt(sum));
// Exercise the exact script and K/W conversions used by the local worker.
function runWorker() {
  const source = page.match(/<script id="source"[^>]*>([\s\S]*?)<\/script>/)[1];
  let reply;
  const self = {postMessage: x => { reply=x; }};
  require("node:vm").compileFunction(source,["self","module"])(self,undefined);
  function job(type,params) {
    reply = null;
    self.onmessage({data:{id:1,type,...params}});
    assert.ok(reply && reply.id===1 && !reply.error,reply?.error);
    return reply.result;
  }
  const limits=job("init",{data:payload});
  assert.equal(limits.cap,index.cap);
  assert.equal(limits.rankEnd,index.rankEnd);
  assert.equal(job("digits",{x:0n,n:7,k:true}),"1221121");
  assert.equal(job("sum",{x:0n,k:true}),0n);
  assert.equal(job("sum",{x:1n,k:true}),1n);
  const rows = data("high_samples.csv").toString().trim().split("\n").slice(1);
  assert.equal(rows.length,4);
  for (const row of rows) {
    const [length,w,k,dw,dk,window]=row.split(",");
    const x=BigInt(length);
    for (const [mode,value,excess] of [[true,k,dk],[false,w,dw]]) {
      const sum=job("sum",{x,k:mode});
      assert.equal(sum,BigInt(value));
      assert.equal(2n*sum-3n*x,BigInt(excess));
    }
    assert.equal(job("digits",{x,n:33,k:true}),window);
    const path=job("path",{x,k:true});
    assert.equal(path.levels.length,32);
    assert.equal(path.levels[31].seed,Number(window[0]));
    console.log("Both prefix sums, the local window and the path agree at",length);
  }
}
runWorker();
if (process.argv.includes("--extended")) {
  for (const name of ["scale_extension","scale_orbits"]) {
    const rows = data(name+".csv").toString().trim().split("\n").slice(1);
    const stride = name==="scale_extension" ? 11 : 119;
    for(let i=0;i<rows.length;i+=stride) {
      const [a,b] = rows[i].split(",").map(BigInt);
      assert.equal(index.sum(a),b);
    }
  }
}
console.log("Offline reader matched the first million digits, the last million-digit arrival, the closest pair, nested tiles and large sums.");
