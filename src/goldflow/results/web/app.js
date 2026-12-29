"use strict";
const $ = (id) => document.getElementById(id);
const specs = JSON.parse($("catalogue").textContent);
const byId = new Map(specs.map((s) => [s.id, s]));
const byName = new Map(specs.map((s) => [s.filename, s]));
const sourceURL = "https://github.com/amirrad98/goldflow/blob/main/";
let files = new Map(),
  views = [],
  assets = new Map(),
  active = null,
  revision = 0;
let assetURLs = [],
  viewToken = "",
  renderError = false;
const cleanPath = (path) => {
  if (
    typeof path !== "string" ||
    !path ||
    path.startsWith("/") ||
    /[\\:\x00]/.test(path) ||
    path.split("/").some((p) => p === ".." || !p)
  )
    throw Error("Invalid path in results manifest.");
  return path;
};
const titleCase = (text) =>
  text.replaceAll("_", " ").replace(/\b\w/g, (c) => c.toUpperCase());
function notice(text, error = false, link = null) {
  const el = $("notice");
  el.replaceChildren();
  el.textContent = text;
  el.hidden = !text;
  el.classList.toggle("error", error);
  if (link) {
    const a = document.createElement("a");
    a.textContent = link.label;
    a.href = link.href;
    a.target = "_blank";
    a.rel = "noopener";
    el.append(a);
  }
}
function releaseURLs() {
  assetURLs.forEach((u) => URL.revokeObjectURL(u));
  assetURLs = [];
}
function closeView() {
  revision++;
  viewToken = "";
  active = null;
  $("workspace").hidden = true;
  $("report").srcdoc = "";
  document.body.classList.remove("expanded");
  $("expand").textContent = "Expand view";
  releaseURLs();
  drawCards();
}
function clearFiles() {
  closeView();
  files.clear();
  views = [];
  assets.clear();
  $("folder").value = "";
  $("files").value = "";
  $("forget").hidden = true;
  $("collection-title").textContent = "Five ways into the results";
  $("collection-note").textContent =
    "Load a folder to activate the views it contains. These tools use the same source templates as the original reports.";
  notice("");
  drawCards();
}
function drawCards() {
  $("view-list").replaceChildren();
  const items = views.length
    ? views
    : specs.map((spec) => ({ viewer: spec.id, path: "", title: spec.title }));
  for (const item of items) {
    const spec = byId.get(item.viewer),
      button = document.createElement("button");
    button.className = "view-card";
    button.disabled = !item.path;
    button.classList.toggle("active", active === item);
    const small = document.createElement("small"),
      title = document.createElement("h3"),
      description = document.createElement("p"),
      state = document.createElement("span");
    small.textContent = item.path
      ? titleCase(item.path.split("/").slice(0, -1).join(" / ") || "Results")
      : "Interactive view";
    title.textContent = spec.title;
    description.textContent = spec.description;
    state.className = "state";
    state.textContent = item.path
      ? "Open experiment ↗"
      : "Available when results are loaded";
    button.append(small, title, description, state);
    button.addEventListener("click", () => openView(item));
    $("view-list").append(button);
  }
}
async function textFile(file) {
  if (file.name.endsWith(".gz")) {
    if (!window.DecompressionStream)
      throw Error(
        "This browser cannot read gzip bundles. Use a current browser or select the original HTML reports.",
      );
    return new Response(
      file.stream().pipeThrough(new DecompressionStream("gzip")),
    ).text();
  }
  return file.text();
}
function validate(data, spec) {
  if (
    !data ||
    typeof data !== "object" ||
    Array.isArray(data) ||
    spec.required.some((key) => !(key in data))
  )
    throw Error(
      "This file is missing required " + spec.title + " display data.",
    );
  return data;
}
function payloadFromHTML(html, spec) {
  const doc = new DOMParser().parseFromString(html, "text/html");
  if (!spec.variable) {
    const script = doc.querySelector("script#payload");
    if (!script)
      throw Error("The report does not contain its display payload.");
    return validate(JSON.parse(script.textContent), spec);
  }
  const pattern = new RegExp("\\bconst\\s+" + spec.variable + "\\s*=\\s*");
  for (const script of doc.scripts) {
    const match = pattern.exec(script.textContent);
    if (!match) continue;
    const raw = script.textContent
      .slice(match.index + match[0].length)
      .trimStart();
    if (raw[0] !== "{") throw Error("Expected a JSON object in the report.");
    let depth = 0,
      quoted = false,
      escaped = false;
    for (let i = 0; i < raw.length; i++) {
      const ch = raw[i];
      if (quoted) {
        if (escaped) escaped = false;
        else if (ch === "\\") escaped = true;
        else if (ch === '"') quoted = false;
      } else if (ch === '"') quoted = true;
      else if (ch === "{" || ch === "[") depth++;
      else if (ch === "}" || ch === "]") {
        depth--;
        if (depth === 0) return validate(JSON.parse(raw.slice(0, i + 1)), spec);
      }
    }
  }
  throw Error("The report does not contain a complete display payload.");
}
async function loadFiles(selection) {
  clearFiles();
  const version = revision;
  try {
    const incoming = new Map();
    for (const file of selection) {
      const path = cleanPath(
        file.webkitRelativePath
          ? file.webkitRelativePath.split("/").slice(1).join("/")
          : file.name,
      );
      if (incoming.has(path))
        throw Error(
          "Two files have the same name. Choose their enclosing folder instead.",
        );
      incoming.set(path, file);
    }
    const manifests = [...incoming.keys()].filter(
      (p) => p.split("/").at(-1) === "goldflow-results.json",
    );
    const foundViews = [],
      foundAssets = new Map();
    if (manifests.length > 1)
      throw Error("Choose one results bundle at a time.");
    if (manifests.length) {
      const manifestPath = manifests[0],
        prefix = manifestPath.slice(0, -"goldflow-results.json".length);
      const manifest = JSON.parse(await incoming.get(manifestPath).text());
      if (
        manifest.format !== "goldflow-results" ||
        manifest.version !== 1 ||
        !Array.isArray(manifest.views) ||
        !Array.isArray(manifest.assets)
      )
        throw Error(
          "Unsupported results manifest. Expected GoldFlow results version 1.",
        );
      const viewPaths = new Set();
      for (const entry of manifest.views) {
        const path = prefix + cleanPath(entry.path),
          payload = prefix + cleanPath(entry.payload);
        if (!byId.has(entry.viewer))
          throw Error("Unknown viewer type: " + entry.viewer);
        if (viewPaths.has(path))
          throw Error("Duplicate report path in manifest: " + path);
        if (!incoming.has(payload))
          throw Error("Missing result file: " + payload);
        viewPaths.add(path);
        foundViews.push({ ...entry, path, payload });
      }
      for (const entry of manifest.assets) {
        const path = prefix + cleanPath(entry.path),
          file = prefix + cleanPath(entry.file);
        if (!incoming.has(file)) throw Error("Missing companion file: " + file);
        foundAssets.set(path, incoming.get(file));
      }
    } else {
      for (const [path, file] of incoming) {
        const spec = byName.get(file.name);
        if (spec) foundViews.push({ viewer: spec.id, path, title: spec.title });
        else if (
          /\.(html|pdf|png|jpe?g|mp4|csv|geojson|gpkg|kmz|tif)$/i.test(path)
        )
          foundAssets.set(path, file);
      }
    }
    if (!foundViews.length)
      throw Error(
        "No completed GoldFlow reports found. Choose a bundle or a folder containing Survey.html, Persistence.html, Paths.html, Lightning_Creek.html or viewer.html.",
      );
    if (version !== revision) return;
    files = incoming;
    views = foundViews;
    assets = foundAssets;
    views.sort(
      (a, b) =>
        specs.findIndex((s) => s.id === a.viewer) -
          specs.findIndex((s) => s.id === b.viewer) ||
        a.path.localeCompare(b.path),
    );
    $("forget").hidden = false;
    $("collection-title").textContent = "Your results collection";
    $("collection-note").textContent =
      views.length +
      " interactive views ready. Files are read only when opened and stay in this browser session.";
    notice("Results loaded. Choose an experiment below.");
    drawCards();
  } catch (error) {
    if (version === revision) {
      notice(error.message, true);
      drawCards();
    }
  }
}
function frameDocument(html, hash = "") {
  viewToken = String(revision) + "-" + Math.random().toString(36).slice(2);
  renderError = false;
  const bridge = `(function(){const token=${JSON.stringify(viewToken)};const send=(kind,value)=>parent.postMessage({goldflow:token,kind,value},'*');addEventListener('error',e=>send('error',e.message));addEventListener('unhandledrejection',e=>send('error',String(e.reason)));addEventListener('load',()=>{if(${JSON.stringify(hash)})location.hash=${JSON.stringify(hash)};send('ready','')});document.addEventListener('click',e=>{const a=e.target.closest('a');if(!a)return;const href=a.getAttribute('href');if(!href||href.startsWith('#'))return;e.preventDefault();send('link',href)});})();`;
  const policy = `<meta http-equiv="Content-Security-Policy" content="default-src 'none'; script-src 'unsafe-inline' 'unsafe-eval'; style-src 'unsafe-inline'; img-src data: blob:; media-src data: blob:; font-src data:; connect-src 'none'; form-action 'none'; base-uri 'none'">`;
  return html.replace(
    /<head[^>]*>/i,
    (head) => head + policy + "<script>" + bridge + "</scr" + "ipt>",
  );
}
function showWorkspace(title, path) {
  $("workspace").hidden = false;
  $("active-title").textContent = title;
  $("active-path").textContent = path;
  $("download").hidden = true;
  $("workspace").scrollIntoView({ behavior: "smooth", block: "start" });
}
function showCompanions(path) {
  const folder = path.slice(0, path.lastIndexOf("/") + 1);
  $("asset-list").replaceChildren();
  let count = 0;
  for (const [name] of assets) {
    if (!name.startsWith(folder)) continue;
    const button = document.createElement("button");
    button.textContent = name.slice(folder.length);
    button.addEventListener("click", () => openAsset(name));
    $("asset-list").append(button);
    count++;
  }
  $("companions").hidden = !count;
  $("asset-count").textContent = "(" + count + ")";
}
async function openView(item, hash = "") {
  const version = ++revision;
  notice("Opening " + item.title + "…");
  releaseURLs();
  try {
    const spec = byId.get(item.viewer),
      file = files.get(item.payload || item.path);
    const text = await textFile(file);
    const data = item.payload
      ? validate(JSON.parse(text), spec)
      : payloadFromHTML(text, spec);
    if (version !== revision) return;
    const raw = JSON.stringify(data).replaceAll("<", "\\u003c");
    const html = spec.html.replace(spec.marker, () => raw);
    active = item;
    drawCards();
    showWorkspace(spec.title, item.path);
    showCompanions(item.path);
    $("generator").hidden = false;
    $("generator").href = sourceURL + spec.generator;
    $("report").srcdoc = frameDocument(html, hash);
  } catch (error) {
    if (version === revision)
      notice("Could not open this result: " + error.message, true);
  }
}
async function openAsset(path) {
  const file = assets.get(path);
  if (!file)
    return notice("This companion file was not included: " + path, true);
  const version = ++revision;
  releaseURLs();
  try {
    const url = URL.createObjectURL(file);
    assetURLs.push(url);
    let html;
    if (/\.html$/i.test(path)) html = await file.text();
    else if (/\.(png|jpe?g|mp4)$/i.test(path))
      html =
        '<!doctype html><html><head><meta name="viewport" content="width=device-width"><style>body{margin:0;background:#f7f6ef;display:grid;place-items:center;min-height:100vh}img,video{max-width:100%;max-height:100vh}</style></head><body>' +
        (/\.mp4$/i.test(path)
          ? '<video controls src="' + url + '"></video>'
          : '<img alt="Result figure" src="' + url + '">') +
        "</body></html>";
    else {
      if (version !== revision) return;
      notice("This export is ready to download.");
      const a = document.createElement("a");
      a.textContent = "Download " + file.name;
      a.href = url;
      a.download = file.name;
      $("notice").append(" ", a);
      return;
    }
    if (version !== revision) return;
    showWorkspace(file.name, path);
    $("generator").hidden = true;
    $("download").href = url;
    $("download").download = file.name;
    $("download").hidden = false;
    $("report").srcdoc = frameDocument(html);
  } catch (error) {
    if (version === revision) notice(error.message, true);
  }
}
window.addEventListener("message", (event) => {
  if (
    event.source !== $("report").contentWindow ||
    !viewToken ||
    event.data?.goldflow !== viewToken
  )
    return;
  const { kind, value } = event.data;
  if (kind === "error") {
    renderError = true;
    notice("The viewer could not render part of this result: " + value, true);
  }
  if (kind === "ready" && !renderError)
    notice("Viewing local results. No files have been uploaded.");
  if (kind !== "link" || !active || typeof value !== "string") return;
  if (/^https?:\/\//i.test(value))
    return notice("External reference", false, {
      label: "Open reference ↗",
      href: value,
    });
  if (/^[a-z]+:/i.test(value)) return;
  const target = new URL(value, "https://results.invalid/" + active.path);
  const path = decodeURIComponent(target.pathname.slice(1));
  const view = views.find((item) => item.path === path);
  if (view) return openView(view, target.hash);
  if (assets.has(path)) return openAsset(path);
  if (/^(studies|docs|src)\//.test(path))
    return notice("Source file", false, {
      label: "Open in repository ↗",
      href: sourceURL + path,
    });
  notice(
    "This companion was not included: " +
      path +
      ". Choose the complete output folder or prepare a bundle with --attachments.",
    true,
  );
});
$("choose").addEventListener("click", () => $("folder").click());
$("choose-files").addEventListener("click", () => $("files").click());
for (const id of ["folder", "files"])
  $(id).addEventListener("change", (event) => {
    if (event.target.files.length) loadFiles([...event.target.files]);
  });
$("forget").addEventListener("click", clearFiles);
$("close").addEventListener("click", closeView);
$("expand").addEventListener("click", () => {
  const expanded = document.body.classList.toggle("expanded");
  $("expand").textContent = expanded ? "Exit expanded view" : "Expand view";
});
document.addEventListener("keydown", (event) => {
  if (event.key === "Escape") {
    document.body.classList.remove("expanded");
    $("expand").textContent = "Expand view";
  }
});
drawCards();
