/* FeatBio · consent question and browser storage
   FeatBio sets no cookies, but EU rules treat other storage in the visitor's browser in the same way. Every page loads this
   file first, and everything the pages keep goes through FBStore:
     accepted              kept in local storage / IndexedDB, also for later visits
     rejected or no answer kept only for this tab (session storage). The last analysis has to pass from one page to the next
                           through IndexedDB: it is tagged with this tab's session and erased the next time FeatBio is opened
   The answer itself is kept in local storage ("fb-consent") and asked again after 12 months, or when VERSION changes.
   If the pages start to store something new, describe it in the Cookies Policy and increase VERSION. */
(() => {
  const VERSION = 1, MONTHS = 12, KEY = "fb-consent", TAG = "fb-session", DB = "featbio", STORE = "runs", OURS = /^pe-/;
  const area = n => { try { return window[n]; } catch (_) { return null; } };          // storage can be blocked by the browser
  const L = () => area("localStorage"), S = () => area("sessionStorage");
  const get = (a, k) => { try { return a.getItem(k); } catch (_) { return null; } };
  const set = (a, k, v) => { try { a.setItem(k, v); return true; } catch (_) { return false; } };
  const del = (a, k) => { try { a.removeItem(k); } catch (_) {} };
  const ours = a => { try { return Object.keys(a).filter(k => OURS.test(k)); } catch (_) { return []; } };

  let memory = null;                                                                  // the answer, if it cannot be stored
  function choice() {
    let c = memory; try { c = JSON.parse(get(L(), KEY)) || memory; } catch (_) {}
    if (!c || c.version !== VERSION || !["accepted", "rejected"].includes(c.choice)) return null;
    const until = new Date(c.date); until.setMonth(until.getMonth() + MONTHS);
    return until > new Date() ? c.choice : null;                                      // an invalid date also asks again
  }
  const accepted = () => choice() === "accepted";
  function tag() { let t = get(S(), TAG); if (!t) { t = Date.now().toString(36) + Math.random().toString(36).slice(2); set(S(), TAG, t); } return t; }

  // ---- the last analysis (IndexedDB). create = false never creates the database
  const open = create => new Promise((res, rej) => {
    const q = indexedDB.open(DB, 1);
    q.onupgradeneeded = () => { if (create) q.result.createObjectStore(STORE); else q.transaction.abort(); };
    q.onsuccess = () => res(q.result); q.onerror = e => { e.preventDefault(); rej(q.error); };
  });
  const request = async (create, mode, f) => { const db = await open(create);
    try { return await new Promise((res, rej) => { const t = db.transaction(STORE, mode), r = f(t.objectStore(STORE)); t.oncomplete = () => res(r.result); t.onerror = t.onabort = () => rej(t.error); }); }
    finally { db.close(); } };
  const saveRun = rec => request(true, "readwrite", s => s.put(accepted() ? rec : { ...rec, session: tag() }, "latest"));
  async function loadRun() {
    let rec; try { rec = await request(false, "readonly", s => s.get("latest")); } catch (_) { return null; }
    return rec && rec.session && !accepted() && rec.session !== get(S(), TAG) ? null : rec || null;
  }
  const deleteRun = () => new Promise(res => { try { const q = indexedDB.deleteDatabase(DB); q.onsuccess = q.onerror = q.onblocked = () => res(); } catch (_) { res(); } });
  // erase an analysis that should not be here: rejected = any that is not of this tab; otherwise only those of closed tabs
  async function sweep(rejected) {
    if (accepted()) return;
    let rec; try { rec = await request(false, "readonly", s => s.get("latest")); } catch (_) { return; }
    if (rec && (rec.session ? rec.session !== get(S(), TAG) : rejected)) await deleteRun();
  }

  // ---- the answer
  async function answer(c) {
    memory = { version: VERSION, choice: c, date: new Date().toISOString() }; set(L(), KEY, JSON.stringify(memory));
    const from = c === "accepted" ? S() : L(), to = c === "accepted" ? L() : S();      // what is in use moves to the right place
    for (const k of ours(from)) { const v = get(from, k); if (c === "accepted" || get(to, k) == null) set(to, k, v); del(from, k); }
    hide(); if (c === "rejected") await sweep(true);
    status();
  }

  window.FBStore = {
    get: k => get(S(), k) ?? get(L(), k),
    set: (k, v) => set(accepted() ? L() : S(), k, v),
    saveRun, loadRun
  };

  // ---- the question
  const CSS = `
.fb-consent{position:fixed;z-index:10000;left:16px;right:16px;bottom:16px;max-width:760px;margin:0 auto;box-sizing:border-box;padding:18px 20px;background:#111113;color:#d4d4d8;border:1px solid #3f3f46;border-radius:14px;box-shadow:0 12px 40px rgba(0,0,0,.6);font:14px/1.55 Inter,system-ui,sans-serif;max-height:calc(100vh - 32px);overflow:auto}
.fb-consent[hidden]{display:none}
.fb-consent h2{margin:0 0 6px;padding:0;border:0;font:600 16px/1.3 Inter,system-ui,sans-serif;color:#fff;letter-spacing:0;text-transform:none}
.fb-consent p{margin:0 0 14px;color:#d4d4d8;font-size:14px;line-height:1.55}
.fb-consent a{color:#93c5fd;text-decoration:underline}
.fb-consent div{display:flex;gap:10px;flex-wrap:wrap}
.fb-consent button{flex:1 1 150px;margin:0;padding:10px 18px;border:1px solid #fff;border-radius:999px;background:#fff;color:#09090b;font:600 14px/1.2 Inter,system-ui,sans-serif;cursor:pointer}
.fb-consent button:hover{background:#e4e4e7}
.fb-consent button:focus-visible,[data-consent-open]:focus-visible{outline:3px solid #60a5fa;outline-offset:2px}
button[data-consent-open]:not([class]){background:none;border:0;padding:0;margin:0;font:inherit;color:#a1a1aa;cursor:pointer}
button[data-consent-open]:not([class]):hover{color:#fff;background:none}`;
  let box = null, opener = null;
  // on a phone, a page wider than the screen would leave part of the question outside: follow the visible area
  function place() { const v = window.visualViewport; if (!v || !box || box.hidden) return;
    const w = Math.min(760, v.width - 32), s = box.style;
    s.right = "auto"; s.margin = "0"; s.width = w + "px"; s.left = v.offsetLeft + (v.width - w) / 2 + "px";
    s.maxHeight = v.height - 32 + "px"; s.bottom = "auto"; s.top = v.offsetTop + v.height - box.offsetHeight - 16 + "px"; }
  function show(from) {
    if (!box) {
      box = document.createElement("section"); box.className = "fb-consent"; box.setAttribute("aria-labelledby", "fb-consent-t");
      box.innerHTML = `<h2 id="fb-consent-t">Cookies and browser storage</h2>
<p>FeatBio uses no cookies, tracking or advertising. With your permission, it keeps your last analysis, your annotations and your display settings in this browser for your next visit. They are never sent to us. If you reject, everything works, but they are only kept for this session. <a href="cookies.html">Cookies Policy</a></p>
<div><button type="button" data-c="rejected">Reject</button><button type="button" data-c="accepted">Accept</button></div>`;
      box.addEventListener("click", e => { const b = e.target.closest("[data-c]"); if (b) answer(b.dataset.c); });
      document.body.appendChild(box);
    }
    box.hidden = false; place(); opener = from || null; if (from) box.querySelector("button").focus();
  }
  function hide() { if (box) box.hidden = true; if (opener) { opener.focus(); opener = null; } }
  function status() { const t = { accepted: "You accepted: your data are kept in this browser for later visits.", rejected: "You rejected: your data are only kept for the current session." }[choice()] || "You have not answered yet: your data are only kept for the current session.";
    document.querySelectorAll("[data-consent-status]").forEach(e => { e.textContent = t; }); }
  addEventListener("storage", e => { if (e.key === KEY) { memory = null; if (choice()) hide(); status(); } });   // answered in another tab

  if (window.visualViewport) for (const e of ["resize", "scroll"]) visualViewport.addEventListener(e, place);

  function start() {
    const st = document.createElement("style"); st.textContent = CSS; document.head.appendChild(st);
    document.addEventListener("click", e => { const b = e.target.closest("[data-consent-open]"); if (b) show(b); });
    status(); if (!choice()) show(); sweep(choice() === "rejected");
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", start); else start();
})();
