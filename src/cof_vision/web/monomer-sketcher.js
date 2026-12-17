/* Small local 2D graph editor. Chemical validation belongs to the RDKit API. */
"use strict";
class MonomerSketcher {
  constructor(svg, onChange = () => {}, onError = () => {}, onSelect = () => {}) {
    this.svg = svg; this.onChange = onChange; this.onError = onError; this.graph = {atoms: [], bonds: []};
    this.onSelect = onSelect; this.tool = "bond"; this.element = "C"; this.order = 1; this.kind = null;
    this.selected = null; this.hover = null;
    this.history = []; this.future = []; this.drag = null; this.scale = 35; this.center = [0, 0];
    svg.addEventListener("pointerdown", event => { try { this.down(event); } catch (error) { this.onError(error.message); } });
    svg.addEventListener("pointermove", event => this.move(event));
    svg.addEventListener("pointerup", event => { try { this.up(event); } catch (error) { this.drag = null; this.draw(); this.onError(error.message); } });
    for (const type of ["pointercancel", "lostpointercapture"]) {
      svg.addEventListener(type, event => {
        if (this.drag?.pointerId === event.pointerId) this.cancelDrag();
      });
    }
    svg.addEventListener("pointerleave", () => { this.hover = null; if (!this.drag) this.draw(); });
    this.bindZoom();
    svg.addEventListener("keydown", event => {
      try { this.key(event); } catch (error) { this.onError(error.message); }
    });
    this.draw();
  }
  clone(value) { return JSON.parse(JSON.stringify(value)); }
  remember(previous = this.clone(this.graph)) { this.history.push(previous); if (this.history.length > 100) this.history.shift(); this.future = []; }
  changed() { this.draw(); this.onChange(this.exportGraph()); }
  exportGraph() { return this.clone(this.graph); }
  load(graph) {
    if (!graph || !Array.isArray(graph.atoms) || !Array.isArray(graph.bonds)) throw new Error("The editor needs atoms and bonds.");
    if (graph.atoms.length > 300) throw new Error("The monomer editor supports up to 300 atoms.");
    const atoms = graph.atoms.map(a => ({...a, element: a.element || a.symbol || "C", x: Number(a.x), y: Number(a.y), charge: Number(a.charge || 0)}));
    if (atoms.some(a => !Number.isFinite(a.x) || !Number.isFinite(a.y))) throw new Error("Atom coordinates must be finite.");
    const bonds = graph.bonds.map(b => ({...b, a: Number(b.a), b: Number(b.b), order: Number(b.order)}));
    if (bonds.some(b => !Number.isInteger(b.a) || !Number.isInteger(b.b) || b.a === b.b || !atoms[b.a] || !atoms[b.b] || ![1, 1.5, 2, 3].includes(b.order) || (b.kind && (b.kind !== "dative" || b.order !== 1)))) throw new Error("Invalid atom reference or bond order.");
    this.remember(); this.graph = {...this.clone(graph), atoms, bonds}; this.selected = null; this.hover = null; this.fit(); this.changed();
  }
  clear() { this.remember(); this.graph = {atoms: [], bonds: []}; this.selected = null; this.hover = null; this.fit(); this.changed(); }
  undo() { if (!this.history.length) return; this.future.push(this.clone(this.graph)); this.graph = this.history.pop(); this.selected = null; this.hover = null; this.fit(); this.changed(); }
  redo() { if (!this.future.length) return; this.history.push(this.clone(this.graph)); this.graph = this.future.pop(); this.selected = null; this.hover = null; this.fit(); this.changed(); }
  setTool(tool, value) {
    this.cancelDrag(); this.tool = tool;
    if (tool === "atom") this.element = value || "C";
    if (tool === "bond") { this.kind = value === "dative" ? value : null; this.order = this.kind ? 1 : Number(value || 1); }
    this.svg.dataset.tool = tool;
    this.svg.dispatchEvent(new CustomEvent("sketchtool", {detail: {tool, value: String(value || "")}}));
    this.draw();
  }
  key(event) {
    if (this.svg.getAttribute("aria-disabled") === "true") return;
    const key = event.key.toLowerCase();
    if (this.drag) { if (key === "escape") { event.preventDefault(); this.cancelDrag(); } return; }
    if (event.ctrlKey || event.metaKey) {
      if(key==="a" && this.classicMode){
        event.preventDefault();this.selectAll();return;
      }
      if (key === "z" || key === "y") {
        event.preventDefault();
        if (key === "y" || event.shiftKey) this.redo();
        else this.undo();
      }
      return;
    }
    if (event.altKey) return;
    if (key === "delete" || key === "backspace") { event.preventDefault(); if(this.selected?.kind!=="group")this.selected=this.hover||this.selected; this.removeSelected(); }
    else if (key === "+" || key === "-") {
      const target=this.hover||this.selected;
      if(target?.kind==="atom"){event.preventDefault();this.selected=target;this.charge((this.graph.atoms[target.index].charge||0)+(key==="+"?1:-1));}
    }
    else if (key === "escape") { this.selected = null; this.draw(); }
    else if (["1", "2", "3", "d"].includes(key)) {
      event.preventDefault();
      const target = this.hover || this.selected;
      this.setTool("bond", key === "d" ? "dative" : key);
      if (target?.kind === "bond") this.changeBond(target.index);
    } else if (["c", "n", "o", "s", "f", "p", "b", "h", "i"].includes(key)) {
      event.preventDefault();
      const target = this.hover || this.selected;
      this.setTool("atom", key.toUpperCase());
      if (target?.kind === "atom") this.placeElement(this.graph.atoms[target.index], target.index);
    }
  }
  capture(event, gesture) {
    this.drag = {...gesture, pointerId: event.pointerId, clientX: event.clientX, clientY: event.clientY};
    this.svg.setPointerCapture(event.pointerId);
  }
  releaseDrag() {
    const drag = this.drag;
    this.drag = null;
    if (this.svg.hasPointerCapture(drag.pointerId)) this.svg.releasePointerCapture(drag.pointerId);
    return drag;
  }
  cancelDrag() {
    if (!this.drag) return;
    if (this.drag.previous) this.graph = this.drag.previous;
    if (this.drag.kind === "pan") this.center = this.drag.center;
    this.releaseDrag(); this.draw();
  }
  fit() {
    if (!this.graph.atoms.length) { this.scale = 35; this.center = [0, 0]; return; }
    const xs = this.graph.atoms.map(a => a.x), ys = this.graph.atoms.map(a => a.y);
    const width = Math.max(...xs) - Math.min(...xs), height = Math.max(...ys) - Math.min(...ys);
    this.center = [(Math.min(...xs) + Math.max(...xs)) / 2, (Math.min(...ys) + Math.max(...ys)) / 2];
    this.scale = Math.min(38, 540 / Math.max(3, width), 270 / Math.max(3, height));
  }
  setScale(value, anchor) {
    // Fit may display an unusually large molecule below the normal wheel range.
    const scale = Math.max(Math.min(5, this.scale), Math.min(140, value));
    if (scale === this.scale) return;
    if (anchor) {
      const shift = 1 - this.scale / scale;
      this.center = [this.center[0] + (anchor.x - this.center[0]) * shift,
                     this.center[1] + (anchor.y - this.center[1]) * shift];
    }
    this.scale = scale;
    this.draw();
  }
  bindZoom() {
    const svg = this.svg;
    const enabled = () => svg.getAttribute("aria-disabled") !== "true";
    let pinchStart = null;
    svg.addEventListener("wheel", event => {
      if (!enabled()) return;
      event.preventDefault();
      if (this.drag || pinchStart !== null || !event.deltaY) return;
      const unit = event.deltaMode === 1 ? 16 : event.deltaMode === 2 ? svg.clientHeight : 1;
      const sensitivity = event.ctrlKey ? 0.01 : 0.002;
      this.setScale(this.scale * Math.exp(-event.deltaY * unit * sensitivity), this.position(event));
    }, {passive: false});
    // The native Mac web view reports trackpad pinches as cumulative gesture events.
    svg.addEventListener("gesturestart", event => {
      if (!enabled()) return;
      event.preventDefault();
      if (!this.drag) pinchStart = this.scale;
    }, {passive: false});
    svg.addEventListener("gesturechange", event => {
      if (pinchStart === null) return;
      event.preventDefault();
      if (!this.drag && event.scale > 0) this.setScale(pinchStart * event.scale, this.position(event));
    }, {passive: false});
    svg.addEventListener("gestureend", event => {
      if (pinchStart !== null) event.preventDefault();
      pinchStart = null;
    }, {passive: false});
  }
  screen(atom) { return [320 + (atom.x - this.center[0]) * this.scale, 180 - (atom.y - this.center[1]) * this.scale]; }
  position(event) {
    const p = new DOMPoint(event.clientX, event.clientY).matrixTransform(this.svg.getScreenCTM().inverse());
    return {x: (p.x - 320) / this.scale + this.center[0], y: (180 - p.y) / this.scale + this.center[1]};
  }
  atomAt(p) { let found = -1, distance = 13 / this.scale; this.graph.atoms.forEach((a, i) => { const d = Math.hypot(a.x - p.x, a.y - p.y); if (d < distance) { found = i; distance = d; } }); return found; }
  bondAt(p) {
    let found = -1, distance = 8 / this.scale;
    this.graph.bonds.forEach((b, i) => { const a = this.graph.atoms[b.a], c = this.graph.atoms[b.b]; const dx = c.x - a.x, dy = c.y - a.y, den = dx * dx + dy * dy; if (!den) return; const t = Math.max(0, Math.min(1, ((p.x - a.x) * dx + (p.y - a.y) * dy) / den)); const d = Math.hypot(p.x - a.x - t * dx, p.y - a.y - t * dy); if (d < distance) { found = i; distance = d; } }); return found;
  }
  hasStereo() { return this.graph.atoms.some(a => a.chiral_tag && !["CHI_UNSPECIFIED", "UNSPECIFIED", "0"].includes(String(a.chiral_tag))) || this.graph.bonds.some(b => (b.stereo && !["STEREONONE", "NONE", "0"].includes(String(b.stereo))) || (b.direction && !["NONE", "0"].includes(String(b.direction)))); }
  connectivityEditable() { if (this.hasStereo()) throw new Error("This monomer has assigned stereochemistry. Move atoms here, or edit its stereospecific SMILES / exported MOL in a full chemical editor to change connectivity."); }
  addAtom(p, element = "C") { if (this.graph.atoms.length >= 300) throw new Error("The editor limit is 300 atoms."); this.graph.atoms.push({element, x: p.x, y: p.y, charge: 0}); return this.graph.atoms.length - 1; }
  addBond(a, b, order = this.order, kind = null) {
    if (a === b) return;
    const old = this.graph.bonds.findIndex(x => (x.a === a && x.b === b) || (x.a === b && x.b === a));
    const bond = {a, b, order, ...(kind ? {kind} : {})};
    if (old >= 0) this.graph.bonds[old] = bond;
    else this.graph.bonds.push(bond);
  }
  changeBond(index) {
    this.connectivityEditable();
    const bond = this.graph.bonds[index];
    if (!bond || (!this.kind && !bond.kind && bond.order === this.order)) return;
    this.remember();
    // Reapplying the arrow tool reverses an existing coordination bond.
    const [a, b] = this.kind && bond.kind ? [bond.b, bond.a] : [bond.a, bond.b];
    this.addBond(a, b, this.order, this.kind);
    this.selected = {kind: "bond", index};
    this.changed();
  }
  placeElement(p, index) {
    this.connectivityEditable();
    if (index < 0 && this.graph.atoms.length >= 300) throw new Error("The editor limit is 300 atoms.");
    if (this.graph.atoms[index]?.element === this.element) { this.selected = {kind: "atom", index}; this.draw(); return; }
    this.remember();
    if (index < 0) index = this.addAtom(p, this.element);
    else {
      const {x, y, charge} = this.graph.atoms[index];
      this.graph.atoms[index] = {element: this.element, x, y, charge};
    }
    this.selected = {kind: "atom", index};
    this.changed();
  }
  deleteAtom(index) { this.graph.atoms.splice(index, 1); this.graph.bonds = this.graph.bonds.filter(b => b.a !== index && b.b !== index).map(b => ({...b, a: b.a > index ? b.a - 1 : b.a, b: b.b > index ? b.b - 1 : b.b})); }
  selectAll(){
    this.setTool("select");this.selected={kind:"group",indices:this.graph.atoms.map((_,i)=>i)};this.draw();
  }
  removeSelected() {
    if (!this.selected) return;
    this.connectivityEditable();this.remember();
    if(this.selected.kind==="group"){
      for(const i of [...this.selected.indices].sort((a,b)=>b-a))this.deleteAtom(i);
    }else if(this.selected.kind==="atom")this.deleteAtom(this.selected.index);
    else this.graph.bonds.splice(this.selected.index,1);
    this.selected=null;this.hover=null;this.changed();
  }
  charge(value) { if (this.selected?.kind !== "atom") return false; this.remember(); this.graph.atoms[this.selected.index].charge = Math.max(-4, Math.min(8, Number(value))); this.changed(); return true; }
  ringPoints(p, existing, count, angle = null) {
    const radius = 1.5 / (2 * Math.sin(Math.PI / count));
    const anchor = this.graph.atoms[existing];
    if (angle === null) {
      angle = 0;
      if (anchor) {
        const neighbors = this.bondDirections(existing);
        // At a terminal atom the incoming substituent should bisect the two
        // ring bonds on the outside of the new ring.
        angle = neighbors.length === 1 ? neighbors[0].angle + Math.PI : this.openAngle(existing, 1);
      }
    }
    const center = anchor ? this.endAt(anchor, angle, radius) : p;
    return Array.from({length: count}, (_, i) => i === 0 && anchor ? anchor :
      this.endAt(center, angle + Math.PI - i * 2 * Math.PI / count, radius));
  }
  ring(p, existing, count, aromatic, angle = null) {
    if (this.graph.atoms.length + count - (existing >= 0 ? 1 : 0) > 300) throw new Error("The editor limit is 300 atoms.");
    const points = this.ringPoints(p, existing, count, angle);
    this.remember();
    const ids = points.map((point, i) => i === 0 && existing >= 0 ? existing : this.addAtom(point));
    for (let i = 0; i < count; i++) this.addBond(ids[i], ids[(i + 1) % count], aromatic && i % 2 === 0 ? 2 : 1);
    this.selected = {kind: "atom", index: ids[0]}; this.changed();
  }
  fusedRingPoints(bond, count, side = null) {
    if (!bond) return null;
    const a = this.graph.atoms[bond.a], b = this.graph.atoms[bond.b];
    const length = Math.hypot(b.x - a.x, b.y - a.y);
    if (length < .01 || bond.kind || bond.order > 2) return null;
    const others = this.graph.atoms.filter(atom => atom !== a && atom !== b);
    let best = null, lowestCrowding = Infinity;
    for (const direction of (side === null ? [1, -1] : [side])) {
      let cursor = b, angle = Math.atan2(b.y - a.y, b.x - a.x), crowding = 0;
      const points = [];
      for (let i = 0; i < count - 2; i++) {
        angle += direction * 2 * Math.PI / count;
        cursor = this.endAt(cursor, angle, length);
        points.push(cursor);
        for (const atom of others) {
          const distance = Math.hypot(cursor.x - atom.x, cursor.y - atom.y) / length;
          if (distance < .55) crowding = Infinity;
          else crowding += Math.max(0, 1.6 - distance) ** 2;
        }
      }
      if (crowding < lowestCrowding) { best = points; lowestCrowding = crowding; }
    }
    return best;
  }
  fuseRing(index,count,aromatic,side = null) {
    const edge=this.graph.bonds[index], points=this.fusedRingPoints(edge,count,side);
    if(!points)throw new Error("Choose a free outside bond for ring fusion.");
    if(this.graph.atoms.length+points.length>300)throw new Error("The editor limit is 300 atoms.");
    const hasPi=atom=>this.graph.bonds.some(b=>(b.a===atom||b.b===atom)&&b.order>1);
    if(aromatic && hasPi(edge.a)!==hasPi(edge.b))throw new Error("Choose a shared edge with compatible conjugation, or draw the ring and set its bond orders.");
    this.remember();
    if(aromatic && !hasPi(edge.a))edge.order=2;
    const path=[edge.b,...points.map(p=>this.addAtom(p)),edge.a];
    for(let i=0;i<path.length-1;i++)this.addBond(path[i],path[i+1],aromatic && i%2===1?2:1);
    this.selected={kind:"bond",index};this.changed();
  }
  bondDirections(index) {
    const atom = this.graph.atoms[index], directions = [];
    for (const bond of this.graph.bonds) {
      if (bond.a !== index && bond.b !== index) continue;
      const neighbor = this.graph.atoms[bond.a === index ? bond.b : bond.a];
      const dx = neighbor.x - atom.x, dy = neighbor.y - atom.y;
      if (Math.hypot(dx, dy) > 1e-8) directions.push({angle: Math.atan2(dy, dx), order: bond.order});
    }
    return directions;
  }
  openAngle(index, order = this.order) {
    const neighbors = this.bondDirections(index);
    if (!neighbors.length) return Math.PI / 6;
    const first = neighbors[0];
    let directions;
    if (neighbors.length === 1) {
      if (order === 3 || first.order === 3 || (order === 2 && first.order === 2)) return first.angle + Math.PI;
      directions = [first.angle + 2 * Math.PI / 3, first.angle - 2 * Math.PI / 3];
    } else {
      // Bisect the actual open sector, including for structures drawn off grid.
      const angles = neighbors.map(n => n.angle).sort((a, b) => a - b);
      const gaps = angles.map((a, i) => (angles[i + 1] ?? angles[0] + 2 * Math.PI) - a);
      const largest = Math.max(...gaps);
      directions = angles.flatMap((angle, i) => gaps[i] >= largest - 1e-8 ? [angle + gaps[i] / 2] : []);
    }
    const atom = this.graph.atoms[index];
    // Resolve equivalent directions away from the rest of the molecule. Even
    // the atom two bonds back matters for a chain to continue as a zigzag.
    let best = directions[0], lowestCrowding = Infinity;
    for (const direction of directions) {
      const tip = this.endAt(atom, direction);
      let crowding = 0;
      for (const other of this.graph.atoms) {
        if (other !== atom) crowding += 1 / (.05 + (tip.x - other.x) ** 2 + (tip.y - other.y) ** 2);
      }
      if (crowding < lowestCrowding - 1e-8) { best = direction; lowestCrowding = crowding; }
    }
    return best;
  }
  endAt(start, angle, length = 1.5) {
    return {x: start.x + length * Math.cos(angle), y: start.y + length * Math.sin(angle)};
  }
  hit(p) {
    const atom = this.atomAt(p);
    if (atom >= 0) return {kind: "atom", index: atom};
    const bond = this.bondAt(p);
    return bond >= 0 ? {kind: "bond", index: bond} : null;
  }
  down(event) {
    if (event.button !== 0 || this.drag || this.svg.getAttribute("aria-disabled")==="true") return; event.preventDefault(); this.svg.focus();
    const p = this.position(event), atom = this.atomAt(p), bond = atom < 0 ? this.bondAt(p) : -1;
    if (this.templatePlacement) {
      this.capture(event, {kind:"template", atom, start:atom < 0 ? p : this.graph.atoms[atom], angle:null});
      this.draw(); return;
    }
    if (this.tool === "pan") {
      this.capture(event, {kind:"pan", origin:p, center:[...this.center]}); return;
    }
    if (this.tool !== "select") this.connectivityEditable();
    const start = atom < 0 ? p : this.graph.atoms[atom];
    if (this.tool === "chain") {
      this.capture(event, {kind:"chain", start, atom, points:[this.endAt(start, this.openAngle(atom, 1))]});
      this.draw(); return;
    }
    if (this.tool.startsWith("ring")) {
      const count = this.tool === "ring5" ? 5 : 6;
      this.capture(event, {kind:"ring", start, atom, bond, count, aromatic:this.tool === "ring-aromatic", angle:null, side:null});
      this.draw(); return;
    }
    if (this.tool === "erase") { this.selected = this.hit(p); this.removeSelected(); return; }
    if (this.tool === "atom") { this.placeElement(p, atom); return; }
    if (this.tool === "select") {
      if(this.classicMode&&atom<0&&bond<0){
        this.selected=null;this.capture(event, {kind:"box",start:p,end:p});
        this.draw();return;
      }
      if(this.classicMode&&atom>=0&&this.selected?.kind==="group"&&this.selected.indices.includes(atom)){
        this.capture(event, {kind:"group",start:p,previous:this.exportGraph(),indices:this.selected.indices});
        return;
      }
      this.selected = this.hit(p);
      if (atom >= 0) {
        const a = this.graph.atoms[atom];
        this.capture(event, {kind:"move", atom, dx:a.x - p.x, dy:a.y - p.y, previous:this.exportGraph()});
      }
      this.draw();
      return;
    }
    if (bond >= 0) { this.changeBond(bond); return; }
    this.capture(event, {kind:"bond", atom, start, end:this.endAt(start, this.openAngle(atom)), target:-1});
    this.draw();
  }
  move(event) {
    if (this.svg.getAttribute("aria-disabled") === "true") return;
    const p = this.position(event), drag = this.drag;
    if (!drag) {
      const hit = this.hit(p);
      if (hit?.kind !== this.hover?.kind || hit?.index !== this.hover?.index) { this.hover = hit; this.draw(); }
      return;
    }
    if (event.pointerId !== drag.pointerId) return;
    if (drag.kind === "move") {
      const atom = this.graph.atoms[drag.atom];
      atom.x = p.x + drag.dx; atom.y = p.y + drag.dy; this.draw(); return;
    }
    if (drag.kind === "pan") {
      this.center=[this.center[0]+drag.origin.x-p.x,this.center[1]+drag.origin.y-p.y];
      this.draw();return;
    }
    if(drag.kind==="box"){drag.end=p;this.draw();return;}
    if(drag.kind==="group"){
      for(const i of drag.indices){
        const before=drag.previous.atoms[i],atom=this.graph.atoms[i];
        atom.x=before.x+p.x-drag.start.x;atom.y=before.y+p.y-drag.start.y;
      }
      this.draw();return;
    }
    this.aim(drag, event, p);
    this.draw();
  }
  aim(drag, event, p) {
    // Measure click tolerance in screen pixels, independent of the drawing zoom.
    const aiming = Math.hypot(event.clientX - drag.clientX, event.clientY - drag.clientY) >= 5;
    const dx = p.x - drag.start.x, dy = p.y - drag.start.y;
    let angle = Math.atan2(dy, dx);
    if (event.shiftKey) angle = Math.round(angle / (Math.PI / 6)) * Math.PI / 6;
    if (drag.kind === "template") {
      drag.angle = aiming ? angle : null;
    } else if (drag.kind === "ring") {
      if (drag.bond >= 0) {
        const edge = this.graph.bonds[drag.bond];
        const a = this.graph.atoms[edge.a], b = this.graph.atoms[edge.b];
        const cross = (b.x-a.x)*(p.y-a.y) - (b.y-a.y)*(p.x-a.x);
        drag.side = aiming && Math.abs(cross) > 1e-6 ? Math.sign(cross) : null;
      } else {
        // A loose ring rotates about its center. An attached ring pivots about its shared atom.
        drag.angle = aiming ? angle + (drag.atom < 0 ? Math.PI : 0) : null;
      }
    } else if (drag.kind === "chain") {
      const count = aiming ? Math.min(32, Math.max(1, Math.round(Math.hypot(dx, dy) / (1.5*Math.cos(Math.PI/6))))) : 1;
      if (!aiming) angle = this.openAngle(drag.atom, 1);
      // Aim the entire zigzag along the cursor ray, including an odd final segment.
      const axis = angle - Math.atan2(count % 2 * Math.sin(Math.PI/6), count * Math.cos(Math.PI/6));
      let tip = drag.start;
      drag.points = Array.from({length:count}, (_, i) => {
        tip = this.endAt(tip, axis + (i % 2 === 0 ? Math.PI/6 : -Math.PI/6));
        return tip;
      });
    } else if (drag.kind === "bond") {
      const hit = aiming ? this.atomAt(p) : -1;
      drag.target = hit === drag.atom ? -1 : hit;
      drag.end = drag.target >= 0 ? this.graph.atoms[drag.target] : this.endAt(drag.start,
        aiming ? angle : this.openAngle(drag.atom), aiming && event.altKey ? Math.max(.5, Math.hypot(dx, dy)) : 1.5);
    }
  }
  up(event) {
    if (!this.drag || this.drag.pointerId !== event.pointerId) return;
    const drag = this.releaseDrag();
    if (drag.kind === "pan") return;
    if(drag.kind==="box"){
      const {start,end}=drag,indices=[];
      this.graph.atoms.forEach((a,i)=>{
        if((a.x-start.x)*(a.x-end.x)<=0&&(a.y-start.y)*(a.y-end.y)<=0)indices.push(i);
      });
      this.selected=indices.length?{kind:"group",indices}:null;this.draw();return;
    }
    if(drag.kind==="group"){
      if(drag.indices.some(i=>Math.hypot(this.graph.atoms[i].x-drag.previous.atoms[i].x,this.graph.atoms[i].y-drag.previous.atoms[i].y)>.001)){
        this.remember(drag.previous);this.changed();
      }else this.draw();
      return;
    }
    if (drag.kind === "move") {
      const before = drag.previous.atoms[drag.atom], after = this.graph.atoms[drag.atom];
      if (Math.hypot(before.x - after.x, before.y - after.y) < .001) { this.graph = drag.previous; this.draw(); return; }
      this.remember(drag.previous); this.changed(); return;
    }
    this.aim(drag, event, this.position(event));
    if (drag.kind === "ring") {
      if (drag.bond >= 0) this.fuseRing(drag.bond, drag.count, drag.aromatic, drag.side);
      else this.ring(drag.start, drag.atom, drag.count, drag.aromatic, drag.angle);
      return;
    }
    if (drag.kind === "template") {
      this.draw();
      this.templatePlacement.commit(drag.start, drag.atom, drag.angle);
      return;
    }
    if (drag.kind === "chain") {
      if(this.graph.atoms.length+Number(drag.atom<0)+drag.points.length>300)throw new Error("The editor limit is 300 atoms.");
      this.remember();
      let last=drag.atom<0?this.addAtom(drag.start):drag.atom;
      for(const point of drag.points){const next=this.addAtom(point);this.addBond(last,next,1);last=next;}
      this.selected={kind:"atom",index:last};this.changed();return;
    }
    if (this.graph.atoms.length + Number(drag.atom < 0) + Number(drag.target < 0) > 300) throw new Error("The editor limit is 300 atoms.");
    this.remember();
    const a = drag.atom >= 0 ? drag.atom : this.addAtom(drag.start);
    const b = drag.target >= 0 ? drag.target : this.addAtom(drag.end);
    this.addBond(a, b, this.order, this.kind); this.selected = {kind: "atom", index: b}; this.changed();
  }
  atomLabel(atom, index=this.graph.atoms.indexOf(atom)) {
    const bonds=this.graph.bonds.filter(b=>b.a===index||b.b===index);
    const normalValence={N:3,O:2};
    let hydrogens=atom.explicit_hs||0;
    if(normalValence[atom.element] && !atom.charge && !atom.no_implicit && !atom.radical_electrons && bonds.every(b=>!b.kind&&Number.isInteger(b.order))){
      const used=bonds.reduce((sum,b)=>sum+b.order,0);
      hydrogens=Math.max(hydrogens,normalValence[atom.element]-used);
    }
    const charge = atom.charge ? (Math.abs(atom.charge) > 1 ? Math.abs(atom.charge) : "") + (atom.charge > 0 ? "+" : "−") : "";
    return `${atom.isotope || ""}${atom.element}${hydrogens ? "H" + (hydrogens > 1 ? hydrogens : "") : ""}${charge}${"•".repeat(atom.radical_electrons||0)}`;
  }
  ringInterior(edge,neighbors) {
    const queue=[edge.a],parent=new Map([[edge.a,-1]]);
    for(let i=0;i<queue.length&&!parent.has(edge.b);i++){
      for(const next of neighbors[queue[i]]){
        if((queue[i]===edge.a&&next===edge.b)||parent.has(next))continue;
        parent.set(next,queue[i]);queue.push(next);
      }
    }
    if(!parent.has(edge.b))return null;
    let x=0,y=0,count=0;
    for(let i=edge.b;i!==-1;i=parent.get(i)){const p=this.graph.atoms[i];x+=p.x;y+=p.y;count++;}
    return this.screen({x:x/count,y:y/count});
  }
  node(name, attrs = {}, text) { const e = document.createElementNS("http://www.w3.org/2000/svg", name); Object.entries(attrs).forEach(([k, v]) => e.setAttribute(k, v)); if (text !== undefined) e.textContent = text; return e; }
  draw() {
    if(this.lastDrawnScale!==this.scale){
      this.lastDrawnScale=this.scale;this.svg.dispatchEvent(new Event("sketchzoom"));
    }
    const s = this.svg; s.replaceChildren();
    if(this.drag?.kind === "ring") {
      const {start, atom, bond, count, angle, side} = this.drag;
      let outline;
      if (bond >= 0) {
        const edge = this.graph.bonds[bond], points = this.fusedRingPoints(edge, count, side);
        if (points) outline = [this.graph.atoms[edge.b], ...points, this.graph.atoms[edge.a]];
      } else {
        const points = this.ringPoints(start, atom, count, angle);
        outline = [...points, points[0]];
      }
      if (outline) s.append(this.node("polyline", {class:"sketch-ring-preview", points:outline.map(p=>this.screen(p).join(",")).join(" "),
        fill:"none", stroke:"#258473", "stroke-width":1.8, "stroke-dasharray":"4 3", "pointer-events":"none"}));
    } else if(!this.drag && !this.templatePlacement && this.tool.startsWith("ring") && this.hover?.kind==="bond"){
      const edge=this.graph.bonds[this.hover.index], points=this.fusedRingPoints(edge,this.tool==="ring5"?5:6);
      if(points)s.append(this.node("polyline",{points:[this.graph.atoms[edge.b],...points,this.graph.atoms[edge.a]].map(p=>this.screen(p).join(",")).join(" "),fill:"none",stroke:"#258473","stroke-width":1.8,"stroke-dasharray":"4 3","pointer-events":"none"}));
    }
    if (!this.graph.atoms.length && !this.drag) { s.append(this.node("text", {x:320,y:165,"text-anchor":"middle",class:"sketch-placeholder"}, "Choose a ring or draw a bond")); s.append(this.node("text", {x:320,y:188,"text-anchor":"middle",class:"sketch-placeholder small"}, "Click an atom to change its element. Drag to connect.")); }
    const neighbors=this.graph.atoms.map(()=>[]);
    for(const b of this.graph.bonds){neighbors[b.a].push(b.b);neighbors[b.b].push(b.a);}
    this.graph.bonds.forEach((b, index) => {
      const a = this.screen(this.graph.atoms[b.a]), c = this.screen(this.graph.atoms[b.b]); const d = Math.hypot(c[0]-a[0],c[1]-a[1]) || 1, nx = -(c[1]-a[1])/d, ny = (c[0]-a[0])/d;
      if (this.selected?.kind === "bond" && this.selected.index === index) s.append(this.node("line",{x1:a[0],y1:a[1],x2:c[0],y2:c[1],stroke:"#b8e2d5","stroke-width":12,"stroke-linecap":"round"}));
      else if (this.hover?.kind === "bond" && this.hover.index === index) s.append(this.node("line",{x1:a[0],y1:a[1],x2:c[0],y2:c[1],class:"sketch-bond-hover"}));
      if (b.kind === "dative") {
        const ux = ny, uy = -nx, acceptor = this.graph.atoms[b.b];
        const label = this.atomLabel(acceptor);
        const inset = label === "C" ? 1 : Math.min((4 * label.length + 2) / Math.abs(ux), 12 / Math.abs(uy));
        const x = c[0] - ux * Math.min(inset, d * .45), y = c[1] - uy * Math.min(inset, d * .45);
        s.append(this.node("line",{x1:a[0],y1:a[1],x2:x,y2:y,class:"sketch-dative"}));
        s.append(this.node("path",{d:`M ${x-ux*7+nx*3} ${y-uy*7+ny*3} L ${x} ${y} L ${x-ux*7-nx*3} ${y-uy*7-ny*3}`,class:"sketch-dative-arrow"}));
        return;
      }
      const center=(b.order===2||b.order===1.5)?this.ringInterior(b,neighbors):null;
      if(center){
        const side=(center[0]-a[0])*nx+(center[1]-a[1])*ny>=0?1:-1;
        const offset=side*Math.min(4,d*.12),trim=Math.min(5,d*.14);
        s.append(this.node("line",{x1:a[0],y1:a[1],x2:c[0],y2:c[1],stroke:"#243c3a","stroke-width":1.8}));
        s.append(this.node("line",{x1:a[0]+nx*offset+ny*trim,y1:a[1]+ny*offset-nx*trim,x2:c[0]+nx*offset-ny*trim,y2:c[1]+ny*offset+nx*trim,stroke:"#243c3a","stroke-width":1.8,...(b.order===1.5?{"stroke-dasharray":"4 3"}:{})}));
        return;
      }
      const offsets = b.order === 3 ? [-4,0,4] : b.order === 2 || b.order === 1.5 ? [-2.5,2.5] : [0];
      offsets.forEach((o,j) => s.append(this.node("line",{x1:a[0]+nx*o,y1:a[1]+ny*o,x2:c[0]+nx*o,y2:c[1]+ny*o,stroke:"#243c3a","stroke-width":1.8,"stroke-linecap":"round",...(b.order===1.5&&j===1?{"stroke-dasharray":"4 3"}:{})})));
    });
    this.graph.atoms.forEach((atom,index) => {
      const [x,y] = this.screen(atom), selected = this.selected?.kind === "group" ? this.selected.indices.includes(index) : this.selected?.kind === "atom" && this.selected.index === index;
      if (selected) s.append(this.node("circle",{cx:x,cy:y,r:12,fill:"#d9f1e8",stroke:"#2b8770"}));
      else if (this.hover?.kind === "atom" && this.hover.index === index) s.append(this.node("circle",{cx:x,cy:y,r:12,class:"sketch-atom-hover"}));
      const degree = neighbors[index].length;
      if (atom.element !== "C" || atom.charge || atom.isotope || atom.explicit_hs || atom.radical_electrons || !degree) {
        const label = this.atomLabel(atom,index);
        s.append(this.node("rect",{x:x-8*label.length/2,y:y-10,width:8*label.length,height:20,fill:"white"}));
        s.append(this.node("text",{x,y:y+5,"text-anchor":"middle",fill:({N:"#3564a6",O:"#b84444",S:"#9a760d",F:"#39834a",Cl:"#39834a",Br:"#934533"})[atom.element]||"#243c3a",class:"sketch-atom"},label));
      } else if (selected) s.append(this.node("circle",{cx:x,cy:y,r:2.5,fill:"#206b56"}));
    });
    if (this.drag?.kind === "bond") { const a=this.screen(this.drag.start),b=this.screen(this.drag.end); s.append(this.node("line",{x1:a[0],y1:a[1],x2:b[0],y2:b[1],stroke:"#31a483","stroke-width":2,"stroke-dasharray":"5 4"})); }
    if(this.drag?.kind==="box"){
      const [x,y]=this.screen(this.drag.start),[u,v]=this.screen(this.drag.end);
      s.append(this.node("rect",{x:Math.min(x,u),y:Math.min(y,v),width:Math.abs(u-x),height:Math.abs(v-y),fill:"#2376ae18",stroke:"#4686ac","stroke-dasharray":"4 3"}));
    }
    if(this.drag?.kind==="chain"){
      const points=[this.drag.start,...this.drag.points].map(p=>this.screen(p).join(",")).join(" ");
      s.append(this.node("polyline",{points,fill:"none",stroke:"#258473","stroke-width":2,"stroke-dasharray":"5 3"}));
    }
    if (this.drag?.kind === "template") this.templatePlacement.preview(this.drag.start, this.drag.atom, this.drag.angle);
    this.onSelect(this.selected?.kind === "atom" ? this.graph.atoms[this.selected.index] : null);
  }
}
window.MonomerSketcher = MonomerSketcher;

function mountElementPicker(dialog, choose) {
  // Columns follow conventional periodic groups for the common elements shown.
  const elements = [
    [1, 1, 1, "H", "Hydrogen"],
    [2, 1, 3, "Li", "Lithium"], [2, 2, 4, "Be", "Beryllium"],
    [2, 13, 5, "B", "Boron"], [2, 14, 6, "C", "Carbon"], [2, 15, 7, "N", "Nitrogen"],
    [2, 16, 8, "O", "Oxygen"], [2, 17, 9, "F", "Fluorine"],
    [3, 1, 11, "Na", "Sodium"], [3, 2, 12, "Mg", "Magnesium"],
    [3, 13, 13, "Al", "Aluminium"], [3, 14, 14, "Si", "Silicon"], [3, 15, 15, "P", "Phosphorus"],
    [3, 16, 16, "S", "Sulfur"], [3, 17, 17, "Cl", "Chlorine"],
    [4, 1, 19, "K", "Potassium"], [4, 2, 20, "Ca", "Calcium"], [4, 3, 21, "Sc", "Scandium"],
    [4, 4, 22, "Ti", "Titanium"], [4, 5, 23, "V", "Vanadium"], [4, 6, 24, "Cr", "Chromium"],
    [4, 7, 25, "Mn", "Manganese"], [4, 8, 26, "Fe", "Iron"], [4, 9, 27, "Co", "Cobalt"],
    [4, 10, 28, "Ni", "Nickel"], [4, 11, 29, "Cu", "Copper"], [4, 12, 30, "Zn", "Zinc"],
    [4, 13, 31, "Ga", "Gallium"], [4, 14, 32, "Ge", "Germanium"], [4, 15, 33, "As", "Arsenic"],
    [4, 16, 34, "Se", "Selenium"], [4, 17, 35, "Br", "Bromine"],
    [5, 1, 37, "Rb", "Rubidium"], [5, 2, 38, "Sr", "Strontium"], [5, 3, 39, "Y", "Yttrium"],
    [5, 4, 40, "Zr", "Zirconium"], [5, 5, 41, "Nb", "Niobium"], [5, 6, 42, "Mo", "Molybdenum"],
    [5, 8, 44, "Ru", "Ruthenium"], [5, 9, 45, "Rh", "Rhodium"], [5, 10, 46, "Pd", "Palladium"],
    [5, 11, 47, "Ag", "Silver"], [5, 12, 48, "Cd", "Cadmium"], [5, 13, 49, "In", "Indium"],
    [5, 14, 50, "Sn", "Tin"], [5, 15, 51, "Sb", "Antimony"], [5, 16, 52, "Te", "Tellurium"], [5, 17, 53, "I", "Iodine"],
    [6, 1, 55, "Cs", "Caesium"], [6, 2, 56, "Ba", "Barium"], [6, 3, 57, "La", "Lanthanum"],
    [6, 4, 72, "Hf", "Hafnium"], [6, 5, 73, "Ta", "Tantalum"], [6, 6, 74, "W", "Tungsten"],
    [6, 7, 75, "Re", "Rhenium"], [6, 8, 76, "Os", "Osmium"], [6, 9, 77, "Ir", "Iridium"],
    [6, 10, 78, "Pt", "Platinum"], [6, 11, 79, "Au", "Gold"], [6, 12, 80, "Hg", "Mercury"],
    [6, 14, 82, "Pb", "Lead"], [6, 15, 83, "Bi", "Bismuth"],
  ];
  const grid = dialog.querySelector("#element-grid"), search = dialog.querySelector("#element-search");
  for (const [period, group, number, symbol, name] of elements) {
    const button = document.createElement("button");
    button.type = "button";
    button.style.gridRow = period; button.style.gridColumn = group;
    button.className = group >= 3 && group <= 12 ? "element-cell transition" : "element-cell";
    button.title = `${name} · atomic number ${number}`;
    button.setAttribute("aria-label", `${name} (${symbol})`);
    button.dataset.search = `${symbol} ${name} ${number}`.toLowerCase();
    const n = document.createElement("small"); n.textContent = number;
    const s = document.createElement("strong"); s.textContent = symbol;
    button.append(n, s);
    button.addEventListener("click", () => { dialog.close(); choose(symbol); });
    grid.append(button);
  }
  function filter() {
    const query = search.value.trim().toLowerCase().replace("aluminum", "aluminium").replace("cesium", "caesium");
    const matches = [...grid.children].filter(button => {
      const found = button.dataset.search.split(" ").some(term => term.startsWith(query));
      button.disabled = !found;
      return found;
    });
    dialog.querySelector("#element-match").textContent = matches.length ? "" : "No matching element in this picker.";
    return matches;
  }
  search.addEventListener("input", filter);
  search.addEventListener("keydown", event => {
    if (event.key !== "Enter") return;
    event.preventDefault();
    const matches = filter();
    if (matches.length === 1) matches[0].click();
    else if (matches.length) matches[0].focus();
  });
  return () => { search.value = ""; filter(); dialog.showModal(); search.focus(); };
}
window.mountElementPicker = mountElementPicker;
