// Weekly goals. Saved to the viewer's own private area of this artifact when that is available, otherwise kept only while the page is open.
// Nothing about the genome goes in here: only goal names, how often, and which days were ticked.
var Tracker = (() => {
  const goals = new Map(), ticks = new Set(), subs = new Set(), early = new Set(); let db = null, base = '', state = 'loading', chain = Promise.resolve();
  const tell = () => subs.forEach(f => f());
  const key = d => `${d.getFullYear()}-${String(d.getMonth() + 1).padStart(2, '0')}-${String(d.getDate()).padStart(2, '0')}`;
  const slug = t => t.toLowerCase().replace(/[^a-z0-9]+/g, '-').replace(/^-|-$/g, '').slice(0, 60) || 'goal';
  // In the phone app, goals and ticks are kept in the app's own storage on the device. The genome is never written anywhere.
  const APP = !!self.GENOME_APP, KEY = 'genome-atlas-goals', keep = () => { try { localStorage.setItem(KEY, JSON.stringify({ goals: [...goals.values()], ticks: [...ticks] })); state = 'device'; } catch { state = 'local'; } };
  const write = f => { if (APP) return keep(); if (!db) return; chain = chain.then(f).then(() => { if (state === 'error') { state = 'saved'; tell(); } }, () => { state = 'error'; tell(); }); };
  async function start() {
    if (APP) { try { const o = JSON.parse(localStorage.getItem(KEY) || '{}'); for (const g of o.goals || []) goals.set(g.id, g); for (const t of o.ticks || []) ticks.add(t); state = 'device'; } catch { state = 'local'; } return tell(); }
    try {
      const [d, u] = await Promise.race([Promise.all([self.claude?.use?.('db'), self.claude?.use?.('user')]), new Promise(r => setTimeout(() => r([null, null]), 12000))]), id = d && u && await u.id();
      if (!id) { state = 'local'; return tell(); }
      base = 'data/users/' + id; let first = true;
      const fail = () => { state = db ? 'error' : 'local'; tell(); };
      d.collection(base).onSnapshot(s => {
        const mine = first ? [...goals.values()] : [], marks = first ? [...early] : []; goals.clear(); s.docs.forEach(x => { const v = x.data(); if (v && typeof v.title === 'string') goals.set(x.id, { id: x.id, title: v.title, times: Math.min(7, Math.max(1, v.times | 0 || 3)), once: !!v.once, done: !!v.done, made: v.made || 0 }); });
        db = d; state = 'saved';
        if (first) { first = false; for (const g of mine) if (!goals.has(g.id)) { goals.set(g.id, g); saveGoal(g); } for (const t of marks) { ticks.add(t); saveTick(t, true); } }
        tell();
      }, fail);
      const from = new Date(); from.setDate(from.getDate() - 70);
      d.collection(base + '/lists/ticks').where('day', '>=', key(from)).onSnapshot(s => { ticks.clear(); if (!db) early.forEach(t => ticks.add(t)); s.docs.forEach(x => { const v = x.data(); if (v?.goal && v?.day) ticks.add(v.goal + '|' + v.day); }); tell(); }, fail);
    } catch { state = db ? 'error' : 'local'; tell(); }
  }
  const saveGoal = g => write(() => db.doc(`${base}/${g.id}`).set({ title: g.title, times: g.times, once: g.once, done: !!g.done, made: g.made }));
  const saveTick = (t, on) => { if (!db) on ? early.add(t) : early.delete(t); const [goal, day] = t.split('|'), ref = () => db.doc(`${base}/lists/ticks/${goal}_${day}`); write(() => on ? ref().set({ goal, day }) : ref().delete()); };
  return {
    start, key, slug, on: f => subs.add(f), get state() { return state; }, list: () => [...goals.values()].sort((a, b) => a.made - b.made || a.title.localeCompare(b.title)), has: t => goals.has(slug(t)),
    add(title, times = 3, once = false) { title = title.trim().slice(0, 90); if (!title) return; const id = slug(title); if (goals.has(id)) return; const g = { id, title, times, once, made: Date.now() }; goals.set(id, g); saveGoal(g); tell(); },
    remove(id) { goals.delete(id); write(() => db.doc(`${base}/${id}`).delete()); for (const t of [...ticks]) if (t.startsWith(id + '|')) { ticks.delete(t); saveTick(t, false); } tell(); },
    times(id, n) { const g = goals.get(id); if (g) { const h = { ...g, times: n }; goals.set(id, h); saveGoal(h); tell(); } },
    wipe() { for (const id of [...goals.keys()]) this.remove(id); for (const t of [...ticks]) { ticks.delete(t); saveTick(t, false); } if (APP) try { localStorage.removeItem(KEY); } catch {} tell(); },
    ticked: (id, day) => ticks.has(id + '|' + day), done: id => !!goals.get(id)?.done,
    toggle(id, day) { const t = id + '|' + day, on = !ticks.has(t); on ? ticks.add(t) : ticks.delete(t); saveTick(t, on); tell(); },
    finish(id) { const g = goals.get(id); if (g) { const h = { ...g, done: !g.done }; goals.set(id, h); saveGoal(h); tell(); } }
  };
})();

// Keeps the one DNA file in this device's own storage (the app's, or this browser's), and only after the person says yes. clear() deletes it at any time.
var Vault = (() => {
  const NAME = 'genome-atlas-file', on = (() => { try { return !!self.indexedDB; } catch { return false; } })(); let info = null, chain = Promise.resolve();
  const ask = r => new Promise((ok, no) => { r.onsuccess = () => ok(r.result); r.onerror = () => no(r.error); });
  const withDb = async (mode, f) => { const q = indexedDB.open(NAME, 1); q.onupgradeneeded = () => q.result.createObjectStore('file'); const db = await ask(q); try { const t = db.transaction('file', mode), end = new Promise((ok, no) => { t.oncomplete = ok; t.onabort = t.onerror = () => no(t.error); }), v = await f(t.objectStore('file')); await end; return v; } finally { db.close(); } };
  const next = f => chain = chain.then(f, f);
  return {
    on, get info() { return info; },
    save: f => next(async () => { try { await withDb('readwrite', s => ask(s.put({ name: f.name, size: f.size, when: Date.now(), blob: f }, 'dna'))); const v = await withDb('readonly', s => ask(s.get('dna'))); if (v?.blob?.size !== f.size) throw 0; info = { name: v.name, size: v.size, when: v.when }; self.navigator.storage?.persist?.()?.catch?.(() => {}); return true; } catch { await wipe(); return false; } }),
    load: () => next(async () => { if (!on) return null; const v = await withDb('readonly', s => ask(s.get('dna'))); if (!v?.blob) return null; info = { name: v.name, size: v.size, when: v.when }; return new File([v.blob], v.name); }),
    clear: () => next(wipe)
  };
  // Empties the record first, then removes the whole database, and only reports success once it is really gone
  async function wipe() { if (!on) return true; try { await withDb('readwrite', s => ask(s.clear())); const left = await withDb('readonly', s => ask(s.count())); if (left) return false; info = null; await new Promise(r => { const d = indexedDB.deleteDatabase(NAME); d.onsuccess = d.onerror = d.onblocked = r; }); return true; } catch { return false; } }
})();
