// Runs the C++ calculator in the background, so the page stays responsive during a long calculation.
//
// The page sends { type, id, ... } and gets messages back:
//   (nothing, when it starts)                          ->  "ready": how many sequences there are
//   { type: "open", id }                               ->  "sequence": its name, first n, method
//   { type: "calculate", id, n, seconds, digits }      ->  "sequence", "started", a "term" for each n, then "done"
// Anything unexpected comes back as "error". To cancel, the page ends this whole worker and starts another one.

importScripts("calculator.js"); // made by Emscripten; defines createCalculator

const starting = createCalculator().catch((error) => {
  // An old browser doesn't know all the instructions in it, such as SIMD, which Safari has had since 16.4.
  if (!String(error.message).includes("CompileError")) throw error;
  throw new Error("This browser is too old to run the calculator. Update it, or try another one.");
});
fetch("data/snapshot.json")
  .then((response) => response.json())
  .then((snapshot) => postMessage({ type: "ready", sequences: snapshot.sequences }))
  .catch(() => {}); // the page then just doesn't say how many there are

// The C++ code decides which data files it needs. This only downloads them.
async function fetchFile(path) {
  const response = await fetch("data/" + path);
  if (response.status === 404) return ""; // nothing about that thousand of A-numbers
  if (!response.ok) throw new Error(`The data file ${path} couldn't be downloaded (error ${response.status}).`);
  return response.text();
}

async function loadFiles(calculator, id) {
  // More than one round, because the terms are only needed if the first file has the sequence.
  for (let paths; (paths = calculator.missingFiles(id)).length > 0; ) {
    for (const path of paths) calculator.addFile(path, await fetchFile(path));
  }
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
