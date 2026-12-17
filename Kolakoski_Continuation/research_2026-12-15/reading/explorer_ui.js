"use strict";
(() => {
  const $ = id => document.getElementById(id);
  const text = (id, value) => { $(id).textContent = value; };
  const on = (id, action) => { $(id).onclick = action; };
  const grouped = new Intl.NumberFormat("en-US");
  const fmt = v => grouped.format(v);
  const sign = v => (v > 0n ? "+" : "") + fmt(v);
  const percent = (count, n, places) => {
    if (!n) return "—";
    const scale = 10n ** BigInt(places);
    const a = (count * scale * 100n + n / 2n) / n;
    return (a / scale).toString() + "." + (a % scale).toString().padStart(places, "0") + "%";
  };
  const zero = 0n, pageSize = 64;
  let k = true, prefix = false, ready = false, busy = false;
  let blockStart = 0n, countLength = 1000000n, amount = 64;
  let cap = 0n, rankEnd = 0n;
  const examples = [
    {button:"twin", start:47514301592537277n, gap:3288305, width:44279},
    {button:"twin24", start:58482253374161489n, gap:6458550, width:66430}
  ];
  let current = null, selected = 0, from = 0, activePath = null;
  let worker, pending = new Map(), serial = 0, pathRequest = 0;
  const status = (msg, error = false) => {
    $("message").hidden = !msg;
    $("message").classList.toggle("error", error);
    text("message", msg);
  };
  function number(id, title) {
    const s = $(id).value.trim();
    if (!/^(?:[0-9]+|[0-9]{1,3}(?:,[0-9]{3})+)$/.test(s) || s.length > 28)
      throw new Error("Enter " + title + " as a nonnegative whole number.");
    return BigInt(s.replaceAll(",", ""));
  }
  function job(type, request = {}, transfer = []) {
    return new Promise((resolve, reject) => {
      const id = ++serial;
      pending.set(id, {resolve, reject});
      worker.postMessage({id, type, ...request}, transfer);
    });
  }
  const showMode = () => {
    for (const [name, state] of [["useK", k], ["useW", !k], ["blockMode", !prefix], ["countMode", prefix]])
      $(name).setAttribute("aria-pressed", String(state));
    $("form").classList.toggle("prefix", prefix);
    $("lenlabel").hidden = prefix;
    text("xlabel", prefix ? "Prefix length" : "Starting position");
    $("at").value = fmt(prefix ? countLength : blockStart);
    $("amount").value = fmt(amount);
    $("go").firstElementChild.textContent = prefix ? "Count digits" : "Read digits";
    const word = k ? "K" : "W";
    text("hint", prefix
      ? "The first digit is included for every positive length. Maximum in " + word + " is " + fmt(rankEnd + BigInt(k)) + "."
      : "Positions start at 0. The last indexed position in " + word + " is " + fmt(cap + BigInt(k) - 1n) + ". Read up to 8,000,000 digits at once.");
  };
  const lock = to => {
    busy = to;
    $("results").classList.toggle("busy", to);
    $("results").inert = to;
    $("results").setAttribute("aria-busy", String(to));
    for (const el of document.querySelectorAll(".controls button,.controls input")) el.disabled = to || !ready;
  };
  function download(file, content, mime) {
    const a = document.createElement("a");
    const url = URL.createObjectURL(new Blob([content], {type:mime}));
    a.href = url; a.download = file;
    document.body.appendChild(a); a.click(); a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 2000);
  }
  function showTrace() {
    if (!activePath) return;
    const h = Number($("height").value);
    const step = activePath.levels[31-h], at = current.start + BigInt(selected);
    const begin = step.start + BigInt(current.k);
    const offset = at - begin;
    const portion = (Number(offset) + .5) / step.n;
    text("level", h + " of 31");
    text("width", fmt(step.n) + (step.n === 1 ? " digit" : " digits"));
    text("seed", "Seed " + step.seed);
    $("marker").style.left = (100*portion) + "%";
    $("fill").style.width = (100*portion) + "%";
    text("location", h === 0
      ? "At height zero this is the selected digit itself."
      : "This tile starts at " + fmt(begin) + ". The digit is number " + fmt(offset+1n) + " in the tile.");
    text("description", "The height-31 tile comes from position " + fmt(activePath.ordinal) +
      " in W. Move the slider to see the tiles inside it.");
  }
  async function select(i, focus = false) {
    if (!current || current.mode !== "digits" || i < 0 || i >= current.value.length) return;
    selected = i;
    const p = current.start + BigInt(i);
    for (const b of $("digits").children) {
      const match = Number(b.dataset.i) === i;
      b.setAttribute("aria-pressed", String(match)); b.tabIndex = match ? 0 : -1;
      if (match && focus) b.focus({preventScroll:true});
    }
    text("selected", current.word + "[" + fmt(p) + "] = " + current.value[i]);
    const request = ++pathRequest;
    try {
      const result = await job("path", {x:p, k:current.k});
      if (request !== pathRequest) return;
      activePath = result;
      $("tracebody").hidden = !activePath;
      if (!result) {
        text("description", "This is the extra initial 1 of K. Select one of the remaining digits to explore its tiles in W.");
      } else showTrace();
    } catch (error) {
      if (request === pathRequest) status(error.message, true);
    }
  }
  function page(begin, choice = begin, focus = false) {
    from = begin;
    const row = current.value, end = Math.min(row.length, begin+pageSize);
    const group = document.createDocumentFragment();
    for (let i = begin; i < end; ++i) {
      const b = document.createElement("button");
      b.type = "button"; b.textContent = row[i]; b.dataset.i = String(i);
      b.className = "digit" + (row[i] === "1" ? " one" : "") +
        (i+1 < end && row[i] === row[i+1] ? " paired" : "");
      b.title = "Position " + fmt(current.start+BigInt(i)) + " · digit " + row[i];
      b.setAttribute("aria-label", b.title);
      b.onclick = () => select(i);
      b.onkeydown = event => {
        if (!["ArrowLeft", "ArrowRight"].includes(event.key)) return;
        event.preventDefault();
        const q = i + (event.key === "ArrowLeft" ? -1 : 1);
        if (q < 0 || q >= row.length) return;
        if (q < begin || q >= end) page(Math.floor(q/pageSize)*pageSize, q, true);
        else select(q, true);
      };
      group.append(b);
    }
    $("digits").replaceChildren(group);
    $("prev").disabled = $("toStart").disabled = begin === 0;
    $("next").disabled = $("toEnd").disabled = end === row.length;
    document.querySelector(".smallnav").hidden = row.length <= pageSize;
    text("slice", row.length <= pageSize
      ? "Select any digit to trace it below."
      : "Showing " + fmt(begin+1) + "–" + fmt(end) + " of " + fmt(row.length) + " digits");
    select(choice, focus);
  }
  function showBlock() {
    const v = current.value, n = BigInt(v.length), p = current.start;
    let twos = 0;
    for (let i = 0; i < v.length; i++) twos += Number(v[i] === "2");
    text("wordname", current.word + " · " + fmt(n) + (n === 1n ? " digit" : " digits"));
    text("range", n === 1n ? "Position " + fmt(p) : "Positions " + fmt(p) + "–" + fmt(p+n-1n));
    text("ones", fmt(v.length-twos)); text("twos", fmt(twos));
    text("difference", sign(2n*BigInt(twos)-n)); text("fraction", percent(BigInt(twos), n, 4));
    const pair = current.pair;
    $("compareCopies").hidden = !pair;
    if (pair) {
      text("compared", "Both copies match the first " + fmt(pair.width) + " digits of W.");
    }
    const message = pair
      ? "The starts are " + fmt(pair.gap) + " sites apart, the minimum possible for this prefix in a smooth word. Trace either copy below."
      : p === 9377242n + BigInt(current.k)
      ? "At this start in W, 22 successive pairs of entering colors agree under the map p ↦ S(p) + 1. The next pair disagrees."
      : p === 31518785095253056n + BigInt(current.k) && n === 1000000n
        ? "This is the last new million-digit smooth word to appear. The recorded position is its first occurrence."
        : p === 31518785094838560n + BigInt(current.k) && n === 1625200n
          ? "This is the longest of 414,497 words of derivative height 31 that first finish at this same position. Its 31st trimmed run derivative is a single 2."
          : "";
    text("note", message); $("note").hidden = !message;
    text("copy", "Copy block");
    page(0, current.k && p === zero && v.length > 1 ? 1 : 0);
  }
  function showCounts() {
    const {word, n, sum} = current, two = sum - n, one = n - two;
    text("prefixname", word + " · Prefix");
    text("prefixrange", n === zero ? "Empty prefix" : "First " + fmt(n) + (n === 1n ? " digit" : " digits"));
    text("p1", fmt(one)); text("p2", fmt(two));
    text("excess", sign(two-one)); text("percent", percent(two,n,10));
    $("balance").hidden = !n;
    $("part1").style.width = n ? percent(one, n, 8) : "0";
    $("part1").style.background = "#dc9360";
    $("part2").style.flex = "1";
    text("sumline", "Digit sum = " + fmt(n) + " + " + fmt(two) + " = " + fmt(sum));
  }
  async function submit() {
    if (!ready || busy) return;
    let x, n, v;
    try {
      x = number("at", prefix ? "the length" : "the starting position");
      if (!prefix) {
        const count = number("amount", "the number of digits");
        if (count < 1n || count > 8000000n) throw new Error("Choose between 1 and 8,000,000 digits.");
        if (x + count > cap + BigInt(k)) throw new Error("This block extends beyond the final digit. Reduce the start or length.");
        n = Number(count);
      } else if (x > rankEnd + BigInt(k)) throw new Error("This prefix exceeds the sum limit. Choose a shorter length.");
      lock(true);
      ++pathRequest;
      status(prefix ? "Computing the exact counts…" : "Reconstructing the block…");
      v = await job(prefix ? "sum" : "digits", {k, x, n});
      const word = k ? "K" : "W";
      if (prefix) {
        countLength = x;
        current = {mode:"sum", word, k, n:x, sum:v};
      } else {
        blockStart = x; amount = n;
        const pair = examples.find(t => x === t.start + BigInt(k) && n === t.gap + t.width);
        if (pair) {
          status("Comparing both copies with the beginning of W…");
          const expected = await job("initial", {n:pair.width});
          if (v.slice(0,pair.width) !== expected || v.slice(pair.gap) !== expected)
            throw new Error("The two copies failed to match the beginning of W.");
        }
        current = {mode:"digits", word, k, start:x, value:v, pair};
      }
      showMode();
      $("results").hidden = false;
      $("samples").hidden = $("trace").hidden = prefix;
      $("statistics").hidden = !prefix;
      if (prefix) showCounts(); else showBlock();
      status("");
    } catch (error) {
      $("results").hidden = true;
      status(error.message, true);
    } finally { lock(false); }
  }
  function change(isK, isPrefix, start, count) {
    if (!ready || busy) return;
    if (start === undefined) {
      try {
        const x = number("at", "the position");
        if (prefix) countLength = x;
        else {
          blockStart = x;
          const n = number("amount", "the number of digits");
          if (n >= 1n && n <= 8000000n) amount = Number(n);
        }
      } catch { /* Keep the previous valid selection. */ }
    } else if (isPrefix) countLength = start;
    else { blockStart = start; amount = count; }
    k = isK; prefix = isPrefix;
    showMode(); submit();
  }
  $("form").onsubmit = e => { e.preventDefault(); submit(); };
  on("useW", () => change(false, prefix));
  on("useK", () => change(true, prefix));
  on("blockMode", () => change(k, false));
  on("countMode", () => change(k, true));
  on("begin", () => change(true, false, 0n, 64));
  on("pairs", () => change(false, false, 9377242n, 64));
  on("million", () => change(true, false, 31518785095253057n, 1000000));
  on("heightLast", () => change(true, false, 31518785094838561n, 1625200));
  on("power", () => change(false, true, 1n << 55n));
  on("high", () => change(true, true, 10n ** 17n));
  for (const t of examples) on(t.button, () => change(false, false, t.start, t.gap + t.width));
  on("toFirst", () => page(0, 0, true));
  on("toSecond", () => page(current.pair.gap, current.pair.gap, true));
  on("toStart", () => page(0));
  on("toEnd", () => page(pageSize * Math.floor((current.value.length-1)/pageSize)));
  on("prev", () => page(Math.max(from-pageSize, 0)));
  on("next", () => page(from+pageSize));
  $("height").oninput = showTrace;
  on("save", () => download(current.word+"_"+current.start+"_"+current.value.length+".txt", current.value, "text/plain"));
  on("csv", () => {
    const {n, word, sum} = current;
    download(word+"_prefix_"+n+".csv", "word,length,sum,ones,twos,excess\n" +
      [word,n,sum,2n*n-sum,sum-n,2n*sum-3n*n].join(",")+"\n", "text/csv");
  });
  on("copy", async () => {
    const value = current.value;
    try { await navigator.clipboard.writeText(value); }
    catch {
      const field = document.createElement("textarea"); field.value = value;
      field.style.cssText = "position:fixed;left:-5000px;top:0";
      document.body.append(field); field.select();
      let ok = false;
      try { ok = document.execCommand("copy"); } catch {}
      field.remove();
      if (!ok) { status("Clipboard access is unavailable. Use Save digits to keep the block.", true); return; }
    }
    text("copy", "Copied");
    setTimeout(() => text("copy", "Copy block"), 1600);
  });
  on("help", () => { $("method").open = false; $("info").showModal(); });
  on("about", () => { $("method").open = true; $("info").showModal(); });
  on("close", () => $("info").close());
  async function boot() {
    lock(true);
    const url = URL.createObjectURL(new Blob([$("source").textContent], {type:"text/javascript"}));
    worker = new Worker(url);
    worker.onmessage = e => {
      const {id, result, error} = e.data, p = pending.get(id);
      if (!p) return;
      pending.delete(id);
      if (error) p.reject(new Error(error)); else p.resolve(result);
    };
    worker.onerror = () => {
      ready = false; lock(true);
      const message = "The reader could not start. Open the downloaded HTML file in a browser with local workers enabled.";
      for (const p of pending.values()) p.reject(new Error(message));
      pending.clear();
      status(message,true);
    };
    const source = $("binary").textContent.trim();
    let bytes;
    if (Uint8Array.fromBase64) bytes = Uint8Array.fromBase64(source);
    else {
      const raw = atob(source);
      bytes = new Uint8Array(raw.length);
      for (let i=0; i<raw.length; ++i) bytes[i] = raw.charCodeAt(i);
    }
    $("binary").remove();
    if (crypto.subtle) {
      const digest = new Uint8Array(await crypto.subtle.digest("SHA-256", bytes.buffer));
      if ([...digest].map(x => x.toString(16).padStart(2,"0")).join("") !== "@@DIGEST@@")
        throw new Error("This copy of the index is incomplete. Download the HTML file again.");
    }
    const limits = await job("init",{data:bytes.buffer},[bytes.buffer]);
    URL.revokeObjectURL(url);
    cap = limits.cap; rankEnd = limits.rankEnd;
    ready = true; lock(false); showMode(); await submit();
  }
  boot().catch(error => status(error.message, true));
})();
