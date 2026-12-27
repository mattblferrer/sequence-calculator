// The page: reads the inputs, talks to worker.js, and shows what comes back.
//
// All sequence values arrive as strings, and this file only cuts and groups them for display. It never calculates with
// them, and never decides a trust label: both come from the C++ code.

"use strict";

const $ = (id) => document.getElementById(id); // shorthand: $("n") is the element with id="n"

const EXAMPLES = [
  ["A000045", "1000", "The 1000th Fibonacci number"],
  ["A000040", "10000", "The 10,000th prime"],
  ["A000041", "500", "Partitions of 500"],
  ["A000142", "0..20", "Factorials up to 20"],
  ["A000110", "0..20", "Bell numbers up to 20"],
  ["A000010", "1000000", "Euler's φ(1,000,000)"],
];

// What the labels look like. The symbols differ too, so nothing depends on color alone.
const TRUST_SYMBOLS = { Published: "✓", Native: "◆", Unproven: "?" };

const PROBLEM_TITLES = {
  Input: "Check the value of n",
  BelowOffset: "That n is before the first term",
  NotAvailable: "This sequence isn't available yet",
  Time: "The time ran out",
  TooLarge: "The numbers got too large",
  Internal: "The calculator has a problem",
};

// ---- worker ----

let worker = null;
let working = false; // is a calculation running?
let sequence = null; // what the worker last said about a sequence
let request = null; // the calculation that is running, or ran last
let terms = []; // its results so far
let timer = 0;

function startWorker() {
  if (worker) worker.terminate();
  worker = new Worker("worker.js");
  worker.onmessage = (event) => receive(event.data);
  worker.onerror = () => {
    stopWaiting();
    showProblem({ failure: "Internal", detail: "The calculator couldn't be loaded. Reload the page to try again." });
  };
}

function receive(message) {
  if (message.type === "ready") {
    $("sequence-count").textContent = message.sequences.toLocaleString("en-US");
    $("snapshot").textContent = ` as of ${longDate(message.date)}`;
  }
  if (message.type === "downloaded") keepForOffline(message.path);
  if (message.type === "sequence") showSequence(message);
  if (message.type === "first terms") showFirstTerms(message);
  if (message.type === "started") {
    if (message.failure) showProblem(message);
    else request.single = message.single;
  }
  if (message.type === "term") receiveTerm(message);
  if (message.type === "done") finish();
  if (message.type === "error") {
    stopWaiting();
    showProblem({ failure: "Internal", detail: message.detail });
  }
}

// sw.js keeps what is downloaded through it. On the very first visit, it only takes over after the first downloads, so they
// are repeated then. The browser usually still has them, so this costs nothing.
const offline = navigator.serviceWorker; // missing in some private windows
const firstVisit = offline && !offline.controller;
const takenOver = new Promise((resolve) => offline?.addEventListener("controllerchange", resolve, { once: true }));

function keepForOffline(path) {
  if (firstVisit) takenOver.then(() => download(path)).catch(() => {});
}

// Ends the worker in the middle of whatever it does, even one huge multiplication.
function cancel(announce) {
  if (!working) return;
  startWorker();
  stopWaiting();
  if (terms.length > 0) finish();
  if (announce) $("announcement").textContent = "Canceled";
}

// ---- calculating ----

function calculate() {
  const id = $("sequence").value.trim();
  if (!/^a?\d{1,6}$/i.test(id)) {
    showProblem({ failure: "Input", title: "Which sequence?", detail: "Enter an A-number such as A000045, or type words from the name and pick a sequence from the list." });
    $("sequence").focus();
    return;
  }
  if (!$("form").reportValidity()) return;
  cancel(false);
  hideMatches();

  const aNumber = "A" + id.replace(/^a/i, "").padStart(6, "0");
  $("sequence").value = aNumber;
  fitInputs();
  request = {
    type: "calculate", id: aNumber, n: $("n").value.trim(),
    seconds: Number($("seconds").value), digits: Number($("max-digits").value),
  };
  terms = [];
  for (const part of ["problem", "result", "table", "how"]) $(part).hidden = true;
  $("rows").replaceChildren();
  $("legend").replaceChildren();
  $("announcement").textContent = "";
  history.replaceState(null, "", linkTo(request));
  markFirstTerm();

  working = true;
  const start = performance.now();
  $("elapsed").textContent = "";
  timer = setInterval(() => {
    const seconds = (performance.now() - start) / 1000;
    if (seconds > 0.2 && $("busy").hidden) { // don't flash it for quick ones
      $("busy").hidden = false;
      $("announcement").textContent = "Computing";
    }
    $("elapsed").textContent = seconds.toFixed(1) + " s";
  }, 100);
  worker.postMessage(request);
}

function stopWaiting() {
  working = false;
  clearInterval(timer);
  $("busy").hidden = true;
}

function receiveTerm(term) {
  if (term.failure) {
    showProblem(term);
    return;
  }
  terms.push(term);
  if (!request.single) addRow(term);
}

function finish() {
  stopWaiting();
  if (terms.length === 0) return;
  if (request.single) showResult(terms[0]);
  else showTable();
  showMethod();
  bringIntoView($(request.single ? "result" : "table"));
}

// On a phone, the question fills the screen, so the answer would be below it.
function bringIntoView(section) {
  const still = matchMedia("(prefers-reduced-motion: reduce)").matches;
  section.scrollIntoView({ block: "nearest", behavior: still ? "auto" : "smooth" });
}

// ---- showing results ----

function linkTo({ id, n }) {
  return "?" + new URLSearchParams({ s: id, n });
}

function count(number, noun) {
  return number.toLocaleString("en-US") + " " + noun + (number === 1 ? "" : "s");
}

// "2026-12-24" -> "December 24, 2026", in any time zone
function longDate(date) {
  return new Date(date).toLocaleDateString("en-US", { dateStyle: "long", timeZone: "UTC" });
}

function showTrust(element, trust) {
  element.dataset.trust = trust;
  element.textContent = `${TRUST_SYMBOLS[trust]} ${trust}`;
}

// "a(100)", with the letter in the typeface for variables
function showMath(element, name, rest) {
  const variable = document.createElement("i");
  variable.textContent = name;
  element.replaceChildren(variable, rest);
}

// The inputs are part of the expression A000045(100) =, so they are as wide as what is in them.
function fitInputs() {
  const words = !/^a?\d*$/i.test($("sequence").value.trim());
  $("sequence").classList.toggle("words", words);
  $("sequence").style.width = words ? "" : `${Math.max($("sequence").value.length, 7) + 1}ch`;
  $("n").style.width = `${Math.max($("n").value.length, 2) + 0.6}ch`;
}

function showSequence(info) {
  if (info.aNumber !== sequence?.aNumber) $("first-terms").replaceChildren();
  sequence = info;
  const about = $("sequence-about");
  about.replaceChildren();
  if (info.name) about.append(info.name, " ");
  if (info.known) {
    const start = document.createElement("span");
    start.className = "together";
    start.textContent = `n = ${info.firstN}`;
    about.append("Starts at ", start, ". ");
  }
  else about.append(`${info.aNumber} isn't available yet. `);
  about.append(oeisLink(info.aNumber));
}

function showFirstTerms({ aNumber, terms }) {
  if (aNumber !== sequence.aNumber) return;
  $("first-terms").replaceChildren(...terms.map(({ n, value }) => {
    const item = document.createElement("li");
    const index = document.createElement("small");
    index.textContent = n;
    item.append(index, value.replace("-", "−"));
    return item;
  }));
  markFirstTerm();
}

// underlines the term that was asked for, if it is one of the first
function markFirstTerm() {
  for (const item of $("first-terms").children) {
    item.classList.toggle("asked", request?.id === sequence.aNumber && item.firstChild.textContent === request.n);
  }
}

function oeisLink(aNumber) {
  const link = document.createElement("a");
  link.href = "https://oeis.org/" + aNumber;
  link.textContent = `${aNumber} in the OEIS`;
  return link;
}

function showResult(term) {
  $("result").hidden = false; // first, because showDigits measures how much fits in a row
  showMath($("result-title"), "a", `(${term.n}) =`);
  showDigits(term.value, false);
  showTrust($("trust-label"), term.trust);
  $("explanation").textContent = term.explanation;
  $("disagrees").hidden = !term.disagrees;
  $("facts").textContent = `${count(term.digits, "digit")}. Computed in ${duration(term.ms)}.`;
  $("announcement").textContent =
    `a(${term.n}) has ${count(term.digits, "digit")}. ${term.trust}. ` + (term.digits <= 30 ? term.value : "");
}

function duration(ms) {
  if (ms < 1) return "less than 1 ms";
  return ms < 1000 ? `${Math.round(ms)} ms` : `${(ms / 1000).toFixed(2)} s`;
}

// Short values are one line in groups of three. Long ones are printed in rows, with the position of each row's first
// digit in front, and with the middle left out until the user asks for it.
function showDigits(value, everything) {
  const box = $("value");
  const minus = value.startsWith("-") ? "−" : "";
  const digits = minus ? value.slice(1) : value;
  $("expand").hidden = true;

  if (digits.length <= 36) {
    const line = document.createElement("p");
    line.className = "short-value";
    if (minus) line.append(minus);
    for (let end = digits.length % 3 || 3, at = 0; at < digits.length; at = end, end += 3) {
      const group = document.createElement("span"); // spaced with CSS, so selecting and copying gives plain digits
      group.textContent = digits.slice(at, end);
      line.append(group);
    }
    box.replaceChildren(line);
    return;
  }

  const print = document.createElement("pre");
  print.className = "long-value";
  print.tabIndex = 0;
  print.role = "group"; // screen readers only read the label of something that has a role
  print.setAttribute("aria-label", `The value, ${count(digits.length, "digit")}`);
  box.replaceChildren(print);

  const gutter = String(digits.length).length;
  print.style.setProperty("--gutter", gutter);
  const perRow = 10 * Math.max(1, Math.floor((widthInCharacters(print) - gutter - 2) / 11));
  const row = (at) => String(at + 1).padStart(gutter) + "  " + digits.slice(at, at + perRow).replace(/(.{10})(?=.)/g, "$1 ");
  const starts = [];
  for (let at = 0; at < digits.length; at += perRow) starts.push(at);

  const HEAD = 6, TAIL = 2;
  const shorten = !everything && starts.length > HEAD + TAIL + 2;
  const lines = shorten ? starts.slice(0, HEAD).map(row) : starts.map(row);
  if (minus) lines[0] = lines[0].replace("  ", " −");
  if (shorten) {
    const tail = starts.slice(-TAIL);
    lines.push(`${" ".repeat(gutter)}  … ${count(tail[0] - HEAD * perRow, "more digit")}`, ...tail.map(row));
    $("expand").hidden = false;
  }
  print.textContent = lines.join("\n");
}

function widthInCharacters(element) {
  const probe = document.createElement("span");
  probe.textContent = "0".repeat(100);
  element.replaceChildren(probe);
  const width = probe.getBoundingClientRect().width / 100;
  const style = getComputedStyle(element);
  return Math.floor((element.clientWidth - parseFloat(style.paddingLeft) - parseFloat(style.paddingRight)) / width);
}

function addRow(term) {
  if (terms.length === 1) {
    $("table-title").textContent = `${request.id}, n = ${request.n}`;
    $("table").hidden = false;
  }
  const row = document.createElement("tr");
  const n = document.createElement("th");
  n.scope = "row";
  n.textContent = term.n;
  const value = document.createElement("td");
  value.textContent = term.digits <= 60 ? term.value
    : `${term.value.slice(0, 20)}…${term.value.slice(-10)} (${count(term.digits, "digit")})`;
  const trust = document.createElement("td");
  showTrust(trust, term.trust);
  if (term.disagrees) trust.append(" (our algorithm disagrees)");
  row.append(n, value, trust);
  $("rows").append(row);
}

function showTable() {
  // each label once, with its explanation
  const explained = new Map(terms.map((term) => [term.trust, term.explanation]));
  $("legend").replaceChildren();
  for (const [trust, explanation] of explained) {
    const label = document.createElement("dt");
    showTrust(label, trust);
    const text = document.createElement("dd");
    text.textContent = explanation;
    $("legend").append(label, text);
  }
  $("announcement").textContent = `${count(terms.length, "term")} computed`;
}

function showMethod() {
  $("method").textContent = sequence.method;
  $("how").hidden = false;
}

function showProblem(problem) {
  $("problem-title").textContent = problem.title || PROBLEM_TITLES[problem.failure];
  const detail = problem.detail;
  $("problem-detail").textContent = detail.charAt(0).toUpperCase() + detail.slice(1) + (/[.?]$/.test(detail) ? "" : ".");
  $("problem-link").replaceChildren(...(problem.failure === "NotAvailable" ? [oeisLink(request.id)] : []));

  const raise = $("raise");
  raise.hidden = !problem.raisingHelps;
  if (problem.raisingHelps) {
    const [input, factor, unit] = problem.failure === "Time" ? [$("seconds"), 6, "second"] : [$("max-digits"), 10, "digit"];
    const higher = Math.min(Number(input.value) * factor, Number(input.max));
    raise.textContent = `Try again with ${count(higher, unit)}`;
    raise.onclick = () => {
      input.value = higher;
      calculate();
    };
  }
  $("problem").hidden = false;
  bringIntoView($("problem"));
  $("announcement").textContent = $("problem-title").textContent + ". " + $("problem-detail").textContent;
}

// ---- searching by name ----

const MAX_MATCHES = 20;

let names = []; // [{ id, name, lower }], from the files downloaded so far
let nameFiles = null; // the ones that are left, in A-number order
let loading = null; // the download that is running
let options = []; // the matches in the list
let searching = false; // the list isn't up to date with what was typed
let takeFirst = false; // Enter was pressed before the matches were there
const isWords = (text) => text.length >= 2 && !/^a?\d+$/i.test(text);
let active = -1; // the highlighted one

async function download(path) {
  const response = await fetch("data/" + path);
  if (!response.ok) throw new Error(`no ${path}`);
  return response;
}

// Downloads the next names: one file at first, then four at a time. Returns false if there are none left.
async function loadNames() {
  nameFiles ??= (await (await download("snapshot.json")).json()).name_files;
  const files = nameFiles.slice(0, names.length === 0 ? 1 : 4);
  const texts = await Promise.all(files.map(async (file) => (await download(`names/${file}.txt`)).text()));
  for (const line of texts.flatMap((text) => text.trimEnd().split("\n"))) {
    names.push({ id: line.slice(0, 7), name: line.slice(8), lower: line.slice(8).toLowerCase() });
  }
  nameFiles = nameFiles.slice(files.length);
  return files.length > 0;
}

// Every word must appear in the name. Names that have the words side by side come first, then lower A-numbers, which
// tend to be the better known sequences.
function findNames(all, text) {
  const phrase = text.toLowerCase();
  const words = phrase.split(/\s+/);
  const together = [], apart = [];
  for (const entry of all) {
    if (entry.lower.includes(phrase)) together.push(entry);
    else if (apart.length < MAX_MATCHES && words.every((word) => entry.lower.includes(word))) apart.push(entry);
    if (together.length === MAX_MATCHES) break;
  }
  return together.concat(apart).slice(0, MAX_MATCHES);
}

async function search() {
  const text = $("sequence").value.trim();
  if (!isWords(text)) {
    hideMatches();
    return;
  }
  const typedOn = () => $("sequence").value.trim() !== text;
  let found = findNames(names, text);
  try {
    // The best known sequences have low numbers, so most searches never need the other files.
    while (found.length < MAX_MATCHES) {
      if (found.length === 0) showMessage("Searching…");
      loading ??= loadNames().finally(() => (loading = null)); // two searches share one download
      const more = await loading;
      if (typedOn()) return;
      if (!more) break;
      found = findNames(names, text);
    }
  } catch {
    searching = false;
    showMessage("The names couldn't be downloaded. Check your connection, or enter an A-number.");
    return;
  }
  searching = false;
  if (found.length === 0) {
    showMessage("No available sequence has these words in its name.");
    return;
  }
  options = found;
  active = -1;
  $("matches").replaceChildren(...found.map((entry, i) => {
    const item = document.createElement("li");
    item.id = "match-" + i;
    item.role = "option";
    const id = document.createElement("b");
    id.textContent = entry.id;
    const name = document.createElement("span");
    name.textContent = entry.name;
    item.append(id, " ", name);
    item.onmousedown = (event) => event.preventDefault(); // keep the focus in the input
    item.onclick = () => choose(i);
    return item;
  }));
  openMatches();
  if (takeFirst) choose(0);
}

function showMessage(text) {
  options = [];
  active = -1;
  const item = document.createElement("li");
  item.className = "message";
  item.role = "option";
  item.setAttribute("aria-disabled", "true");
  item.textContent = text;
  $("matches").replaceChildren(item);
  openMatches();
}

function openMatches() {
  $("matches").hidden = false;
  $("sequence").setAttribute("aria-expanded", "true");
  $("sequence").removeAttribute("aria-activedescendant");
}

function hideMatches() {
  $("matches").hidden = true;
  $("sequence").setAttribute("aria-expanded", "false");
  $("sequence").removeAttribute("aria-activedescendant");
  options = [];
  active = -1;
  searching = takeFirst = false;
}

function highlight(i) {
  const items = $("matches").children;
  if (active >= 0) items[active].removeAttribute("aria-selected");
  active = (i + options.length) % options.length;
  items[active].setAttribute("aria-selected", "true");
  items[active].scrollIntoView({ block: "nearest" });
  $("sequence").setAttribute("aria-activedescendant", items[active].id);
}

function choose(i) {
  $("sequence").value = options[i].id;
  fitInputs();
  hideMatches();
  openSequence();
  $("n").focus();
  $("n").select();
}

// shows the name of the sequence that was picked or typed, before anything is calculated
function openSequence() {
  const id = $("sequence").value.trim();
  if (/^a?\d{1,6}$/i.test(id) && !working) worker.postMessage({ type: "open", id: /^a/i.test(id) ? id : "A" + id });
}

// ---- buttons ----

async function copy(button, text) {
  const label = button.textContent;
  try {
    await navigator.clipboard.writeText(text);
    button.textContent = "Copied";
  } catch {
    button.textContent = "Copying isn't allowed here";
  }
  setTimeout(() => (button.textContent = label), 1500);
}

function save(name, text) {
  const link = document.createElement("a");
  link.href = URL.createObjectURL(new Blob([text], { type: "text/plain" }));
  link.download = name;
  link.click();
  URL.revokeObjectURL(link.href);
}

const tableText = () => terms.map((term) => `${term.n} ${term.value}\n`).join("");
const fullLink = () => new URL(linkTo(request), location.href).href;

function setUp() {
  $("form").onsubmit = (event) => {
    event.preventDefault();
    calculate();
  };
  $("cancel").onclick = () => cancel(true);
  $("open-about").onclick = () => $("about").showModal();
  $("close-about").onclick = () => $("about").close();

  let waiting = 0;
  $("n").oninput = fitInputs;
  $("sequence").oninput = () => {
    fitInputs();
    searching = true;
    takeFirst = false;
    if (active >= 0) $("matches").children[active].removeAttribute("aria-selected"); // it was for the old text
    $("sequence").removeAttribute("aria-activedescendant");
    active = -1;
    clearTimeout(waiting);
    waiting = setTimeout(search, 150); // wait for a pause in the typing
  };
  $("sequence").onchange = openSequence;
  $("sequence").onblur = hideMatches;
  $("sequence").onkeydown = (event) => {
    if (event.key === "Escape") hideMatches();
    if (event.key === "Enter" && searching && active < 0) {
      if (!isWords($("sequence").value.trim())) return; // an A-number needs no search
      takeFirst = true;
      event.preventDefault();
      return;
    }
    if (options.length === 0) return;
    if (event.key === "ArrowDown") highlight(active + 1);
    else if (event.key === "ArrowUp") highlight(active < 0 ? options.length - 1 : active - 1);
    else if (event.key === "Enter") choose(Math.max(active, 0));
    else return;
    event.preventDefault();
  };

  $("expand").onclick = () => showDigits(terms[0].value, true);
  $("copy").onclick = () => copy($("copy"), terms[0].value);
  $("copy-link").onclick = () => copy($("copy-link"), fullLink());
  $("copy-table").onclick = () => copy($("copy-table"), tableText());
  $("copy-table-link").onclick = () => copy($("copy-table-link"), fullLink());
  $("download").onclick = () => save(`${request.id}(${terms[0].n}).txt`, terms[0].value + "\n");
  $("download-table").onclick = () => save(`${request.id}.txt`, tableText());

  for (const [id, n, text] of EXAMPLES) {
    const link = document.createElement("a");
    link.href = linkTo({ id, n });
    const expression = document.createElement("span");
    expression.className = "math";
    expression.textContent = `${id}(${n})`;
    link.append(expression, " ", text);
    link.onclick = (event) => {
      if (event.ctrlKey || event.metaKey || event.shiftKey) return; // let the browser open a new tab
      event.preventDefault();
      $("sequence").value = id;
      $("n").value = n;
      calculate();
    };
    const item = document.createElement("li");
    item.append(link);
    document.querySelector("#examples ul").append(item);
  }

  offline?.register("sw.js").catch(() => {}); // without it, the page only needs a connection
  startWorker();
  // How many digits fit in a row depends on the font, which can arrive after the first result.
  document.fonts.load('1em "Page Digits"').then(() => {
    if (!$("result").hidden) showDigits(terms[0].value, false);
  });

  // a shared link has the sequence and n in it, as ?s=A000045&n=100
  const shared = new URLSearchParams(location.search);
  $("sequence").value = shared.get("s") || "A000045";
  $("n").value = shared.get("n") || "100";
  fitInputs();
  if (shared.has("s") && shared.has("n")) calculate();
  else openSequence();
}

setUp();
