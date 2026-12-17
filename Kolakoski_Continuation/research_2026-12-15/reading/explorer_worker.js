// Offline reader of the height-31 index. Absolute physical positions stay
// BigInts. Numbers only hold ordinals, keys and small local offsets.
"use strict";
// Restore all KOLWIDX2 bytes from the compact HTML payload. The signed
// residual needs only 27 bits in this data set. All positions remain exact.
function unpackExplorerIndex(buffer) {
  const src = new DataView(buffer);
  const tag = i => new TextDecoder().decode(new Uint8Array(buffer,i,8));
  const u32 = i => src.getUint32(i,true);
  const check = ok => { if (!ok) throw new Error("Invalid compact directory"); };
  check(tag(0) === "KOLWGAP1" && tag(8) === "KOLWIDX2" && u32(16) === 31);
  const count = u32(32), kinds = u32(36), first = 40 + 4*kinds;
  const end = first + 9*count;
  check(count > 1 && kinds > 0 && kinds <= 8192 && end + 8 <= buffer.byteLength);
  check(tag(end) === "KOLWDRV1" && (buffer.byteLength-end-8)%24 === 0);
  const dst = new Uint8Array(24 + 16*count + buffer.byteLength-end);
  const out = new DataView(dst.buffer);
  dst.set(new Uint8Array(buffer,8,24));
  let pos = 0n, t = 0;
  for (let i=first, p=24; i<end; i+=9, p+=16) {
    const r = src.getInt32(i,true);
    const key = ((r & 31) << 8) | src.getUint8(i+4);
    check(key < kinds);
    const step = u32(40 + 4*key);
    const delta = 287627*step + (r >> 5);
    check(i === first ? !step && !delta : step > 0 && step <= 262144 && delta > 0);
    t += step;
    pos += BigInt(delta);
    out.setUint32(p,step,true);
    out.setBigUint64(p+4,pos,true);
    out.setUint32(p+12,u32(i+5),true);
  }
  check(BigInt(t) === src.getBigUint64(24,true));
  dst.set(new Uint8Array(buffer,end),24+16*count);
  return dst.buffer;
}

function openWordIndex(buffer) {
  const data = new DataView(buffer);
  const u32 = p => data.getUint32(p, true);
  const u64 = p => data.getBigUint64(p, true);
  const check = (ok, why) => { if (!ok) throw new Error(why || "Index check failed"); };
  const small = n => {
    const a = Number(n);
    check(Number.isSafeInteger(a), "Offset exceeds the exact integer range");
    return a;
  };
  const tag = p => new TextDecoder().decode(new Uint8Array(buffer, p, 8));
  const H = u32(8), stride = u32(12), top = small(u64(16));
  const variable = tag(0) === "KOLWIDX2";
  check((variable || tag(0) === "KOLWIDX1") && H === 31 &&
        stride > 0 && stride <= 2097152 && top > 0 && top < 2**44);
  const bytes = variable ? 16 : 12;
  const offsets = variable ? new Float64Array(Math.floor((buffer.byteLength - 24) / bytes)) : null;
  let size = Math.ceil(top / stride) + 1;
  if (variable) {
    let t = 0;
    size = 0;
    while (t < top) {
      const inc = u32(24 + size * bytes);
      check(!size ? inc === 0 : inc > 0 && inc <= stride && t + inc <= top);
      t += inc;
      offsets[size++] = t;
    }
  }
  const base = 24 + size * bytes;
  check(tag(base) === "KOLWDRV1");
  const smallSize = (buffer.byteLength - base - 8) / 24;
  check(Number.isInteger(smallSize) && smallSize > 1);
  const pos = j => u64(12 + (j+1)*bytes);
  const phase = j => u32(20 + (j+1)*bytes);
  const ordinal = j => variable ? offsets[j] : Math.min(top, j * stride);
  const sPos = j => small(u64(base + 8 + 24 * j));
  const sPhase = j => small(u64(base + 16 + 24 * j));
  const sImage = j => small(u64(base + 24 + 24 * j));
  const cap = pos(size - 1);
  const binary = (limit, condition) => {
    let lo = 0, hi = limit;
    while (lo + 1 < hi) {
      const mid = (lo + hi) >>> 1;
      if (condition(mid)) lo = mid;
      else hi = mid;
    }
    return lo;
  };
  const before = x => binary(size, i => pos(i) <= x);
  const beforeSmall = t => binary(smallSize, i => sPos(i) <= t);

  // Tables use one orientation of the final color. Complementing that
  // color leaves the length unchanged and flips just the last phase bit.
  const D = 20, storage = 1 << (D + 2);
  const widths = new Uint32Array(storage), turns = new Uint32Array(storage);
  widths[1] = 1;
  widths[2] = 1; widths[3] = 2; turns[2] = turns[3] = 2;
  for (let h = 2; h <= D + 1; h++) {
    const bit = 1 << h, m = bit >>> 1;
    for (let t = 0; t < m; t++) {
      const first = m + t;
      const secondKey = turns[first] + (t & 1);
      const second = m + (secondKey & (m - 1));
      const a = bit + 2 * t, toggle = (1 - (t & 1)) * 2;
      widths[a] = widths[first];
      turns[a] = 2 * turns[first] + toggle;
      widths[a+1] = widths[a] + widths[second];
      turns[a+1] = 2 * (turns[second] ^ (secondKey & m)) + toggle;
    }
  }
  // Avoid allocating arrays or objects in the recursive tile traversal.
  let width = 0, next = 0, total = 0;
  function step(h, key) {
    if (h <= D + 1) {
      if (h === 0) { width = 1; next = 0; return; }
      const bit = 1 << h, j = bit + (key & (bit - 1));
      width = widths[j]; next = turns[j] ^ (key & bit);
      return;
    }
    const first = Math.floor(key / 2);
    step(h-1, first);
    if (key & 1) {
      const a = width;
      step(h-1, next + (first & 1));
      width += a;
    }
    next = next * 2 + 2 - (key & 2);
  }
  function whole(h, key) {
    if (h <= D) {
      const bit = 1 << h, b = 2 * bit;
      width = widths[bit + (key & (bit - 1))];
      const j = b + (key & (b - 1));
      total = widths[j]; next = turns[j] ^ (key & b);
      return;
    }
    // key may contain 33 bits. A bitwise right shift loses the top bit.
    const first = Math.floor(key / 2);
    whole(h-1, first);
    if (key & 1) {
      const a = width, b = total;
      whole(h-1, next + (first & 1));
      width += a; total += b;
    }
    next = next * 2 + 2 - (key & 2);
  }
  function partial(h, key, n) {
    if (!n) return 0;
    if (!h) { check(n === 1); return 1 + (key & 1); }
    const first = Math.floor(key / 2);
    whole(h-1, first);
    if (n <= width) return partial(h-1, first, n);
    check(key & 1);
    return total + partial(h-1, next + (first & 1), n - width);
  }
  const raw = new Uint8Array(smallSize * 64 + 2);
  raw[0] = raw[1] = 1;
  for (let run = 1, p = 2; p < raw.length; run++) {
    const v = 1 - (run & 1);
    raw[p++] = v;
    if (raw[run]) raw[p++] = v;
  }
  let a = new Uint8Array(1 << 20), b = new Uint8Array(1 << 20);
  function expand(key) {
    a[0] = key & 1;
    let n = 1;
    for (let h = 1; h <= H; ++h) {
      if (2 * n > b.length) b = new Uint8Array(2 * n);
      let count = 0, c = (key >>> h) & 1;
      for (let i = 0; i < n; i++) {
        b[count] = b[count + 1] = c;
        count += 1 + a[i]; c ^= 1;
      }
      n = count;
      const tmp = a; a = b; b = tmp;
    }
    return a.subarray(0, n);
  }
  function rankSmall(t) {
    check(t >= 0 && t <= top);
    const i = beforeSmall(t);
    let p = i * 64, x = sPos(i), y = sImage(i), v = sPhase(i);
    while (x < t) {
      const key = v + raw[p++];
      whole(H, key);
      if (x + width > t) return y + partial(H, key, t - x);
      x += width; v = next; y += total;
    }
    return y;
  }
  function driver(start, end) {
    check(start <= end && end <= top);
    const i = beforeSmall(start), out = new Uint8Array(end - start);
    let p = i * 64, x = sPos(i), v = sPhase(i) % 4294967296;
    while (x < end) {
      const key = v + raw[p++];
      step(H, key);
      if (x + width > start) {
        const z = expand(key);
        check(z.length === width);
        out.set(z.subarray(Math.max(0, start - x), Math.min(width, end - x)),
                Math.max(0, x - start));
      }
      x += width; v = next;
    }
    return out;
  }
  function cut(t) {
    check(Number.isSafeInteger(t) && t >= 0 && t <= top);
    if (t === top) return cap;
    const i = variable ? binary(size, j => ordinal(j) <= t) : Math.floor(t / stride);
    const segment = driver(ordinal(i), t);
    let offset = 0, v = phase(i);
    for (let j = 0; j < segment.length; j++) {
      step(H, v + segment[j]);
      offset += width; v = next;
    }
    return pos(i) + BigInt(offset);
  }
  const rankEnd = pos(binary(size-1, i => rankSmall(ordinal(i)) <= top) + 1);
  check(cap >= 31518785096545294n && rankEnd >= 21012537312081567n && rankEnd <= cap);
  function sum(n) {
    check(n >= 0n && n <= rankEnd, "Prefix length is outside the index");
    if (n <= BigInt(top)) return BigInt(rankSmall(Number(n)));
    const i = before(n === rankEnd ? n - 1n : n);
    const t = ordinal(i), start = pos(i), image = cut(rankSmall(t));
    let needed = small(n - start), offset = 0;
    if (!needed) return image;
    let v = phase(i) + ((start & 1n) ? 0 : 4294967296);
    const row = driver(t, ordinal(i+1));
    for (let j = 0; j < row.length; j++) {
      const key = v + row[j];
      whole(H, key);
      if (width > needed) return image + BigInt(offset + partial(H, key, needed));
      needed -= width; offset += total;
      if (!needed) return image + BigInt(offset);
      v = next;
    }
    throw new Error("Incomplete sum in index");
  }

  function digits(start, n) {
    const end = start + BigInt(n);
    check(start >= 0n && end <= cap && n >= 0 && n <= 8000000, "Window outside index");
    if (!n) return {text: "", tiles: []};
    const i = before(start), t = ordinal(i);
    const stop = ordinal(before(end-1n)+1);
    const segment = driver(t, stop), rawStart = pos(i);
    const left = small(start - rawStart), right = left + n;
    const result = new Uint8Array(n), tiles = [];
    let x = 0, v = phase(i), offset = 0;
    for (let j = 0; j < segment.length && x < right; j++) {
      const key = v + segment[j];
      step(H, key);
      if (x + width > left) {
        const z = expand(key);
        check(z.length === width);
        const lo = Math.max(left-x, 0), hi = Math.min(right-x, width);
        tiles.push({t: t+j, key, start: rawStart+BigInt(x), width});
        for (let k = lo; k < hi; k++) result[offset++] = 49 + z[k];
      }
      x += width; v = next;
    }
    check(offset === n);
    return {text: new TextDecoder().decode(result), tiles};
  }
  function path(tiles, x) {
    const tile = tiles.find(e => x >= e.start && x < e.start + BigInt(e.width));
    check(!!tile);
    const levels = [];
    let key = tile.key, start = tile.start, n = tile.width;
    for (let h = H; h >= 0; h--) {
      const seed = 1 + (key & 1);
      check(start <= x && x < start + BigInt(n));
      levels.push({h, seed, start, n});
      if (!h) break;
      const child = Math.floor(key / 2);
      step(h-1, child);
      const insideFirst = x < start + BigInt(width);
      if (insideFirst) {
        n = width; key = child;
      } else {
        check(seed === 2);
        start += BigInt(width); n -= width; key = next + (child & 1);
      }
      levels[levels.length-1].part = seed === 1 ? 0 : (insideFirst ? 1 : 2);
    }
    check(n === 1 && start === x);
    return {ordinal: tile.t, levels};
  }
  return {cap, rankEnd, digits, sum, path, cut};
}

if (typeof module === "object" && module.exports) {
  module.exports = openWordIndex;
  module.exports.unpack = unpackExplorerIndex;
} else {
  let index, last;
  self.onmessage = function (event) {
    const {id, type, data, k, x, n} = event.data;
    try {
      let result;
      const offset = k ? 1n : 0n;
      if (type === "init") {
        index = openWordIndex(unpackExplorerIndex(data));
        result = {cap: index.cap, rankEnd: index.rankEnd};
      } else if (type === "sum") {
        result = x < offset ? 0n : index.sum(x-offset)+offset;
      } else if (type === "digits") {
        const initial = x < offset && n > 0;
        last = index.digits(initial ? 0n : x-offset, n - Number(initial));
        result = (initial ? "1" : "") + last.text;
      } else if (type === "initial") {
        // Keep the old tile list for tracing positions in the displayed span.
        result = index.digits(0n, n).text;
      } else if (type === "path") {
        result = x < offset ? null : index.path(last.tiles, x-offset);
      } else throw new Error("Unknown operation");
      self.postMessage({id, result});
    } catch (error) {
      self.postMessage({id, error: error.message});
    }
  };
}
