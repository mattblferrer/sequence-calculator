// A service worker: it keeps a copy of every file that the page downloads, so that the page also opens without a connection,
// with the sequences that were opened before.
//
// With a connection, everything still comes from the site, so a new version shows up at once.

"use strict";

const CACHE = "sequence-calculator"; // other sites on the same domain can have caches too
const PAGE = [
  "./", "style.css", "app.js", "worker.js", "calculator.js", "calculator.wasm", "favicon.svg", "data/snapshot.json",
  "data/LICENSES.md", "fonts/OFL.txt", "fonts/KaTeX_Main-Regular.woff2", "fonts/KaTeX_Math-Italic.woff2",
  "fonts/atkinson-hyperlegible-next-latin-wght-normal.woff2", "fonts/atkinson-hyperlegible-mono-latin-wght-normal.woff2",
];

oninstall = (event) => {
  skipWaiting();
  event.waitUntil(caches.open(CACHE).then((cache) => cache.addAll(PAGE)));
};
onactivate = (event) => event.waitUntil(clients.claim());

onfetch = (event) => {
  const url = new URL(event.request.url);
  if (event.request.method === "GET" && url.origin === location.origin) event.respondWith(answer(event, url));
};

async function answer(event, url) {
  const cache = await caches.open(CACHE);
  const address = url.origin + url.pathname; // the page is the same for all sequences, so ?s=A000045&n=100 doesn't matter
  let response;
  try {
    response = await fetch(event.request);
  } catch {
    return (await cache.match(address)) ?? Response.error();
  }
  if (worthKeeping(response, address)) event.waitUntil(keep(cache, address, response.clone()));
  return response;
}

const isData = (address) => address.startsWith(new URL("data/", location.href).href);

// A missing data file means that there is nothing about those sequences, so that is an answer too.
function worthKeeping(response, address) {
  return response.status === 200 || (response.status === 404 && isData(address));
}

const version = (response) => response.headers.get("etag") ?? response.headers.get("last-modified");

async function keep(cache, address, response) {
  const isCalculator = address.endsWith("/calculator.wasm");
  const old = isCalculator && (await cache.match(address));
  await cache.put(address, response);
  if (old && version(old) !== version(response)) await renewData(cache);
}

// A new calculator may not understand the old data files, so they go first, and are then downloaded again.
async function renewData(cache) {
  const addresses = (await cache.keys()).map((request) => request.url).filter(isData);
  await Promise.all(addresses.map((address) => cache.delete(address)));
  await Promise.all(addresses.map(async (address) => {
    const response = await fetch(address, { cache: "no-cache" });
    if (worthKeeping(response, address)) await cache.put(address, response);
  }));
}
