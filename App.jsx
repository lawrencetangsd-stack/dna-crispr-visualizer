import React, { useMemo, useState } from "react";
import { LineChart, Line, XAxis, YAxis, Tooltip, ResponsiveContainer } from "recharts";

// --- helpers ---
const cleanSeq = (s) => (s || "").toUpperCase().replace(/[^ACGT]/g, "");

const complement = { A: "T", T: "A", C: "G", G: "C" };
const colors = { A: "#22c55e", T: "#ef4444", C: "#06b6d4", G: "#f59e0b" };
const nucleotideNames = { A: "Adenine", T: "Thymine", C: "Cytosine", G: "Guanine" };

const CODON_TABLE = {
  TTT: "F", TTC: "F", TTA: "L", TTG: "L",
  CTT: "L", CTC: "L", CTA: "L", CTG: "L",
  ATT: "I", ATC: "I", ATA: "I", ATG: "M",
  GTT: "V", GTC: "V", GTA: "V", GTG: "V",
  TCT: "S", TCC: "S", TCA: "S", TCG: "S",
  CCT: "P", CCC: "P", CCA: "P", CCG: "P",
  ACT: "T", ACC: "T", ACA: "T", ACG: "T",
  GCT: "A", GCC: "A", GCA: "A", GCG: "A",
  TAT: "Y", TAC: "Y", TAA: "*", TAG: "*",
  CAT: "H", CAC: "H", CAA: "Q", CAG: "Q",
  AAT: "N", AAC: "N", AAA: "K", AAG: "K",
  GAT: "D", GAC: "D", GAA: "E", GAG: "E",
  TGT: "C", TGC: "C", TGA: "*", TGG: "W",
  CGT: "R", CGC: "R", CGA: "R", CGG: "R",
  AGT: "S", AGC: "S", AGA: "R", AGG: "R",
  GGT: "G", GGC: "G", GGA: "G", GGG: "G",
};

function translate(seq, frame = 0) {
  const a = [];
  for (let i = frame; i + 2 < seq.length; i += 3) {
    const codon = seq.slice(i, i + 3);
    a.push(CODON_TABLE[codon] || "?");
  }
  return a.join("");
}

function findORFs(seq, minAA = 30) {
  const res = [];
  const stops = new Set(["TAA", "TAG", "TGA"]);
  for (let frame = 0; frame < 3; frame++) {
    let i = frame;
    while (i + 2 < seq.length) {
      const codon = seq.slice(i, i + 3);
      if (codon === "ATG") {
        let j = i + 3;
        while (j + 2 < seq.length && !stops.has(seq.slice(j, j + 3))) j += 3;
        if (j + 2 < seq.length && (j - i) / 3 >= minAA) {
          res.push({ start: i, end: j + 3, frame, aaLen: (j - i) / 3 });
        }
        i = j + 3;
      } else {
        i += 3;
      }
    }
  }
  return res.sort((a, b) => a.start - b.start);
}

function reverseComplement(seq) {
  return seq
    .split("")
    .reverse()
    .map((b) => complement[b] || "N")
    .join("");
}

function gcSeries(seq, window = 50) {
  const out = [];
  const n = Math.max(window, 1);
  for (let i = 0; i < seq.length; i += n) {
    const s = seq.slice(i, Math.min(seq.length, i + n));
    const gc = (s.match(/[GC]/g) || []).length / Math.max(s.length, 1);
    out.push({ x: i + 1, gc: Math.round(gc * 1000) / 10 });
  }
  return out;
}

function findSpCas9Sites(seq) {
  // Find 20bp guide immediately followed by NGG (PAM) on + strand and - strand
  const sites = [];
  // + strand
  for (let i = 0; i + 23 <= seq.length; i++) {
    const guide = seq.slice(i, i + 20);
    const pam = seq.slice(i + 20, i + 23);
    if (/^[ACGT]{20}$/.test(guide) && /^[ACGT]GG$/.test(pam)) {
      sites.push({ pos: i, strand: "+", guide, pam });
    }
  }
  // - strand (search on reverse complement, then map back)
  const rc = reverseComplement(seq);
  for (let i = 0; i + 23 <= rc.length; i++) {
    const guide = rc.slice(i, i + 20);
    const pam = rc.slice(i + 20, i + 23);
    if (/^[ACGT]{20}$/.test(guide) && /^[ACGT]GG$/.test(pam)) {
      // Map rc index back to original coordinates
      const endOnPlus = seq.length - i;
      const startOnPlus = endOnPlus - 23;
      sites.push({ pos: startOnPlus, strand: "-", guide: reverseComplement(guide), pam: reverseComplement(pam) });
    }
  }
  // naive on-target score: GC between 40-80% and no long homopolymers
  return sites.map((s) => {
    const gc = ((s.guide.match(/[GC]/g) || []).length / 20) * 100;
    const homopolymer = /(A{5,}|C{5,}|G{5,}|T{5,})/.test(s.guide);
    let score = 60;
    score += Math.max(0, 20 - Math.abs(gc - 60));
    if (homopolymer) score -= 20;
    return { ...s, gc: Math.round(gc), score: Math.max(0, Math.min(100, Math.round(score))) };
  });
}

function DoubleHelix({ seq, height = 240 }) {
  // Simple 2D double-helix using SVG sinusoidal backbones with connecting rungs colored by base
  const width = 720;
  const n = Math.min(seq.length, 120);
  const pts = new Array(n).fill(0).map((_, i) => {
    const t = (i / n) * Math.PI * 4; // 2 turns
    const xLeft = 120 + 80 * Math.sin(t);
    const xRight = 600 + 80 * Math.sin(t + Math.PI);
    const y = 20 + (i / n) * (height - 40);
    return { i, y, xLeft, xRight };
  });
  return (
    <svg className="w-full" viewBox={`0 0 ${width} ${height}`}>
      {/* backbones */}
      <polyline
        fill="none"
        stroke="#9ca3af"
        strokeWidth={2}
        points={pts.map((p) => `${p.xLeft},${p.y}`).join(" ")}
      />
      <polyline
        fill="none"
        stroke="#9ca3af"
        strokeWidth={2}
        points={pts.map((p) => `${p.xRight},${p.y}`).join(" ")}
      />
      {/* rungs */}
      {pts.map((p) => {
        const base = seq[p.i] || "A";
        const c = colors[base] || "#6366f1";
        return (
          <line
            key={p.i}
            x1={p.xLeft}
            y1={p.y}
            x2={p.xRight}
            y2={p.y}
            stroke={c}
            strokeWidth={3}
            opacity={0.9}
          />
        );
      })}
      {/* legend */}
      <g>
        {(["A", "T", "C", "G"]).map((b, idx) => (
          <g key={b}>
            <rect x={20} y={20 + idx * 22} width={14} height={14} fill={colors[b]} rx={2} />
            <text x={40} y={31 + idx * 22} fontSize={12} fill="#e5e7eb">{b} = {nucleotideNames[b]}</text>
          </g>
        ))}
      </g>
    </svg>
  );
}

export default function App() {
  const [raw, setRaw] = useState("ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG");
  const [win, setWin] = useState(50);

  const seq = useMemo(() => cleanSeq(raw), [raw]);
  const rc = useMemo(() => reverseComplement(seq), [seq]);
  const length = seq.length;
  const gc = useMemo(() => (seq.match(/[GC]/g) || []).length / Math.max(length, 1), [seq, length]);
  const series = useMemo(() => gcSeries(seq, win), [seq, win]);
  const orfs = useMemo(() => findORFs(seq, 20), [seq]);
  const guides = useMemo(() => findSpCas9Sites(seq).slice(0, 50), [seq]);

  return (
    <div className="min-h-screen w-full bg-slate-900 text-slate-100">
      <div className="mx-auto max-w-7xl px-6 py-8">
        <header className="mb-6 flex flex-col gap-2 sm:flex-row sm:items-end sm:justify-between">
          <div>
            <h1 className="text-2xl sm:text-3xl font-bold tracking-tight">DNA & CRISPR Visualizer</h1>
            <p className="text-slate-300">Paste a DNA sequence (ACGT). Explore GC% trends, ORFs, translations, and SpCas9 sites.</p>
          </div>
          <div className="flex gap-2">
            <button
              className="px-3 py-2 rounded-xl bg-sky-600 hover:bg-sky-500 text-sm"
              onClick={() => setRaw("" +
                "GGGAAATTAACCCGGGTTTATGAAAAAATTTGGGCCCATGCGTACGTTAGCTAGCTAGGGTAAATGAATTCGCGGCCGCAATTAACCCTCACTAAAGGGA"
              )}
            >Load Sample</button>
            <button
              className="px-3 py-2 rounded-xl bg-slate-700 hover:bg-slate-600 text-sm"
              onClick={() => setRaw("")}
            >Clear</button>
          </div>
        </header>

        {/* Input */}
        <div className="grid grid-cols-1 lg:grid-cols-3 gap-6">
          <div className="lg:col-span-2">
            <textarea
              className="w-full h-40 p-3 rounded-2xl bg-slate-800 outline-none ring-1 ring-slate-700 focus:ring-sky-500 font-mono text-sm"
              value={raw}
              onChange={(e) => setRaw(e.target.value)}
              placeholder="Paste FASTA or raw sequence here (ACGT only will be kept)"
            />
            <div className="mt-3 grid grid-cols-2 sm:grid-cols-4 gap-3">
              <div className="rounded-2xl bg-slate-800 p-4"><div className="text-slate-400 text-xs">Length</div><div className="text-xl font-semibold">{length.toLocaleString()} bp</div></div>
              <div className="rounded-2xl bg-slate-800 p-4"><div className="text-slate-400 text-xs">GC%</div><div className="text-xl font-semibold">{(gc*100).toFixed(1)}%</div></div>
              <div className="rounded-2xl bg-slate-800 p-4"><div className="text-slate-400 text-xs">ORFs ≥20aa</div><div className="text-xl font-semibold">{orfs.length}</div></div>
              <div className="rounded-2xl bg-slate-800 p-4"><div className="text-slate-400 text-xs">SpCas9 sites</div><div className="text-xl font-semibold">{guides.length}</div></div>
            </div>

            <div className="mt-6 rounded-2xl bg-slate-800 p-4">
              <div className="flex items-center justify-between gap-4">
                <h2 className="font-semibold">GC content (window = {win} bp)</h2>
                <input type="range" min={20} max={200} value={win} onChange={(e)=>setWin(parseInt(e.target.value))} />
              </div>
              <div className="h-48 mt-2">
                <ResponsiveContainer width="100%" height="100%">
                  <LineChart data={series} margin={{ top: 10, right: 20, left: 0, bottom: 0 }}>
                    <XAxis dataKey="x" tick={{ fill: "#94a3b8" }} tickLine={false} axisLine={{ stroke: "#334155" }} />
                    <YAxis domain={[0, 100]} tick={{ fill: "#94a3b8" }} tickLine={false} axisLine={{ stroke: "#334155" }} />
                    <Tooltip contentStyle={{ background: "#0f172a", border: "1px solid #334155", color: "#e2e8f0" }} />
                    <Line type="monotone" dataKey="gc" dot={false} strokeWidth={2} />
                  </LineChart>
                </ResponsiveContainer>
              </div>
            </div>

            <div className="mt-6 rounded-2xl bg-slate-800 p-4">
              <h2 className="font-semibold mb-2">Double Helix (first 120 bp)</h2>
              <DoubleHelix seq={seq} />
              <div className="text-xs text-slate-400 mt-2">Color legend — A: Adenine (green), T: Thymine (red), C: Cytosine (cyan), G: Guanine (amber)</div>
            </div>
          </div>

          {/* Right column */}
          <div className="space-y-6">
            <div className="rounded-2xl bg-slate-800 p-4">
              <h2 className="font-semibold mb-2">Forward translation (frame 0)</h2>
              <div className="font-mono text-sm break-words whitespace-pre-wrap bg-slate-900/40 p-3 rounded-xl">
                {translate(seq, 0)}
              </div>
            </div>

            <div className="rounded-2xl bg-slate-800 p-4">
              <h2 className="font-semibold mb-2">Putative ORFs (≥20 aa)</h2>
              {orfs.length === 0 ? (
                <div className="text-slate-400 text-sm">None found.</div>
              ) : (
                <ul className="space-y-2 text-sm">
                  {orfs.map((o, idx) => (
                    <li key={idx} className="rounded-xl bg-slate-900/40 p-2">
                      <div className="flex items-center justify-between">
                        <span>Frame {o.frame} • {o.aaLen} aa</span>
                        <span className="text-slate-400">{o.start + 1}–{o.end}</span>
                      </div>
                    </li>
                  ))}
                </ul>
              )}
            </div>

            <div className="rounded-2xl bg-slate-800 p-4">
              <h2 className="font-semibold mb-2">SpCas9 candidate sites (NGG PAM)</h2>
              {guides.length === 0 ? (
                <div className="text-slate-400 text-sm">No NGG sites detected.</div>
              ) : (
                <div className="max-h-64 overflow-auto pr-1">
                  <table className="w-full text-left text-sm">
                    <thead className="text-slate-400">
                      <tr>
                        <th className="py-1">Pos</th>
                        <th>Strand</th>
                        <th>Guide (20bp)</th>
                        <th>PAM</th>
                        <th>GC%</th>
                        <th>Score</th>
                      </tr>
                    </thead>
                    <tbody>
                      {guides.map((g, i) => (
                        <tr key={i} className="border-t border-slate-700/60">
                          <td className="py-1">{g.pos + 1}</td>
                          <td>{g.strand}</td>
                          <td className="font-mono">{g.guide}</td>
                          <td className="font-mono">{g.pam}</td>
                          <td>{g.gc}%</td>
                          <td>{g.score}</td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>
              )}
              <p className="text-xs text-slate-400 mt-2">Scores here are simplistic and for demo only. Validate with proper tools (e.g., CRISPOR, Benchling) before any lab use.</p>
            </div>

            <div className="rounded-2xl bg-slate-800 p-4">
              <h2 className="font-semibold mb-2">Reverse complement</h2>
              <div className="font-mono text-xs break-words whitespace-pre-wrap bg-slate-900/40 p-3 rounded-xl max-h-40 overflow-auto">
                {rc}
              </div>
            </div>
          </div>
        </div>

        <footer className="mt-10 text-xs text-slate-400">
          Built as a lightweight prototype. Paste your sequence to explore; no data leaves your browser.
        </footer>
      </div>
    </div>
  );
}
