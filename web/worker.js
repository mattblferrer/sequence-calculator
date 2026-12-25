// Runs the C++ calculator in the background, so the page stays responsive during a long calculation.
//
// The page sends { type, id, ... } and gets messages back:
//   (nothing, when it starts)                          ->  "ready": how many sequences there are
//   { type: "open", id }                               ->  "sequence": its name, first n, method
//   { type: "calculate", id, n, seconds, digits }      ->  "sequence", "started", a "term" for each n, then "done"
// Anything unexpected comes back as "error". To cancel, the page ends this whole worker and starts another one.

importScripts("calculator.js"); // made by Emscripten; defines createCalculator

const starting = createCalculator();
starting.then((calculator) => postMessage({ type: "ready", sequences: calculator.sequenceCount() }));

// The C++ code decides which data files it needs. This only downloads them.
async function fetchFile(path) {
  const response = await fetch("data/" + path);
  if (response.status === 404) return ""; // no published terms: it can still be computed
  if (!response.ok) throw new Error(`The data file ${path} couldn't be downloaded (error ${response.status}).`);
  return response.text();
}

async function loadFiles(calculator, id) {
  for (const path of calculator.missingFiles(id)) calculator.addFile(path, await fetchFile(path));
}

async function handle(request) {
  const calculator = await starting;
  const id = calculator.readId(request.id);
  if (id === 0) {
    postMessage({ type: "error", detail: `"${request.id}" is not an A-number, such as A000045.` });
    return;
  }
  await loadFiles(calculator, id);
  postMessage({ type: "sequence", ...calculator.describe(id) });
  if (request.type !== "calculate") return;

  const start = calculator.start(id, request.n, request.seconds, request.digits);
  postMessage({ type: "started", ...start });
  if (!start.failure) {
    for (let term; (term = calculator.nextTerm()) !== null; ) postMessage({ type: "term", ...term });
  }
  postMessage({ type: "done" });
}

// One request at a time, in order.
let previous = Promise.resolve();
onmessage = (event) => {
  previous = previous.then(() => handle(event.data)).catch((error) => {
    const offline = error instanceof TypeError; // what fetch throws without a connection
    postMessage({
      type: "error",
      detail: offline ? "The data couldn't be downloaded. Check your connection and try again."
                      : error.message || "The calculator stopped unexpectedly.",
    });
  });
};
