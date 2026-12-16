// Builds the Supplementary Material document for Study 1.
// Usage: node build_supplement.js <data root, the folder holding output/> <output path> [journal map .json] [dataset .json]
// Reads output/tables/supplementary/manifest.json and the TSVs it names, plus
// S1_strobe_checklist.tsv as Table S1. Landscape, so wide tables fit.
// Supplementary Methods, Results and Figures come from supplement_text.js.
// supplement_text.js and S1_strobe_checklist.tsv are manuscript content and are not part of
// this repository: they are read from $SUPPLEMENT_SOURCES, by default ../manuscript_sources/.
// Optional 3rd argument: a journal map (ccs_supplement_map.json) that keeps only the
// tables it lists, renumbers them (Table 1S...), relabels every cross-reference, and
// points the other tables to the Supplementary Dataset (Tables D1...).
const fs = require('fs');
const path = require('path');
const {
  Document, Packer, Paragraph, TextRun, HeadingLevel, AlignmentType, PageOrientation,
  PageNumber, Footer, Table, TableRow, TableCell, WidthType, ShadingType, PageBreak,
  ImageRun
} = require('docx');
const SOURCES = process.env.SUPPLEMENT_SOURCES || path.join(__dirname, '..', 'manuscript_sources');
const TEXT = require(path.join(SOURCES, 'supplement_text.js'));

const PROJ = process.argv[2];
const OUT  = process.argv[3];
const SUP  = path.join(PROJ, 'output/tables/supplementary');
const CFG  = process.argv[4] ? JSON.parse(fs.readFileSync(process.argv[4], 'utf8')) : null;

// ---- journal relabelling (only with a map) ----
function expandIds(list) {
  // "S25-S28", "S23a-c", "S22a, S22b", "S18 and S19" -> ids in manifest order
  const ord = CFG.order, out = [];
  const idx = (id, last) => {
    const re = new RegExp('^' + id + (/[a-d]$/.test(id) ? '$' : '[a-d]?$'));
    const hits = ord.map((x, i) => re.test(x) ? i : -1).filter(i => i >= 0);
    if (!hits.length) throw new Error('unknown table ' + id);
    return last ? hits[hits.length - 1] : hits[0];
  };
  list.split(/\s*(?:,|\band\b)\s*/).filter(Boolean).forEach(tok => {
    const m = tok.match(/^(S\d+)([a-d]?)(?:\s*[-\u2013]\s*(S?\d*)([a-d]?))?$/);
    if (!m) throw new Error('cannot parse ' + tok);
    const a = m[1] + m[2];
    if (m[3] === undefined) { for (let i = idx(a, false); i <= idx(a, true); i++) out.push(ord[i]); return; }
    const b = (m[3] ? (m[3].startsWith('S') ? m[3] : 'S' + m[3]) : m[1]) + m[4];
    for (let i = idx(a, false); i <= idx(b, true); i++) out.push(ord[i]);
  });
  return out;
}
function compressLabels(labels, prefix, suffix) {
  const nums = labels.map(l => parseInt(l.replace(/\D/g, ''), 10)).sort((x, y) => x - y);
  const parts = []; let i = 0;
  while (i < nums.length) {
    let j = i; while (j + 1 < nums.length && nums[j + 1] === nums[j] + 1) j++;
    const f = (n) => prefix + n + suffix;
    parts.push(j - i >= 2 ? `${f(nums[i])}-${f(nums[j])}` : nums.slice(i, j + 1).map(f).join(', '));
    i = j + 1;
  }
  const joined = parts.join(', ').replace(/, ([^,]*)$/, ' and $1');
  return (nums.length > 1 ? 'Tables ' : 'Table ') + joined;
}
function relabel(s) {
  if (!CFG || !s) return s;
  s = s.replace(/(?:Supplementary )?Tables? (S\d+[a-d]?(?:(?:\s*[-\u2013]\s*S?\d*[a-d]?)|(?:,\s*|\s+and\s+)S\d+[a-d]?)*)/g, (all, list) => {
    const ids = expandIds(list);
    const inSup = ids.filter(id => CFG.table[id]).map(id => CFG.table[id]);
    const inSet = ids.filter(id => CFG.dataset[id]).map(id => CFG.dataset[id]);
    const a = inSup.length ? compressLabels(inSup, '', 'S') : '';
    const b = inSet.length ? 'Supplementary Dataset ' + compressLabels(inSet, 'D', '') : '';
    return [a, b].filter(Boolean).join(' and ');
  });
  return s.replace(/(?:Supplementary )?Figure S(\d)/g, 'Figure $1S');
}
const fixTitle = (t) => CFG ? CFG.title_fix.reduce((x, [a, b]) => x.split(a).join(b), t) : t;

const FONT = 'Arial';
const CONTENT_W = 12960;          // landscape Letter, 1-inch margins
const MANUSCRIPT_TITLE = 'Tracheal aspirates and nasal swabs poorly reflect the bronchoalveolar microbiome in mechanically ventilated patients: a retrospective paired three-compartment analysis of the MicroNAV cohort';

const readTsv = (p) => fs.readFileSync(p, 'utf8').replace(/\n$/, '').split('\n').map(r => r.split('\t'));

// Column headers come from R, so they are snake_case; make them readable.
const prettyHeader = (h) => {
  const special = {
    n: 'n', auc: 'AUC', r2_compartment: 'R2, compartment', p_compartment: 'P, compartment',
    dispersion_p: 'P, dispersion', ci_low: '95% CI, lower', ci_high: '95% CI, upper',
    p_binomial: 'P (binomial)', p_wilcoxon: 'P (Wilcoxon)', p_permutation: 'P (permutation)',
    patient_id: 'Patient ID', ppv: 'PPV', npv: 'NPV', df: 'df', r2: 'R2'
  };
  const k = h.toLowerCase();
  if (special[k]) return special[k];
  let s = h.replace(/_/g, ' ');
  s = s.replace(/\bbal\b/gi, 'BAL').replace(/\bts\b/gi, 'TS').replace(/\bpct\b/g, '%')
       .replace(/\biqr\b/gi, 'IQR').replace(/\bq75\b/gi, '75th centile')
       .replace(/\bsumofsqs\b/gi, 'Sum of squares').replace(/\bp value\b/i, 'P value');
  return s.charAt(0).toUpperCase() + s.slice(1);
};

function widthsFor(rows) {
  const ncol = rows[0].length;
  const weight = Array(ncol).fill(0);
  rows.forEach(r => r.forEach((c, j) => {
    // long prose columns should not swallow the table: damp their weight
    const len = (c || '').length;
    weight[j] = Math.max(weight[j], len > 60 ? 60 + Math.sqrt(len - 60) * 4 : len);
  }));
  const min = 6;
  const adj = weight.map(w => Math.max(w, min));
  const total = adj.reduce((a, b) => a + b, 0);
  // floor of 700 twips per column only when the columns can all afford it
  const floor = Math.min(700, Math.floor(CONTENT_W / ncol));
  const out = adj.map(w => Math.max(floor, Math.round(CONTENT_W * w / total)));
  // force the widths to sum exactly to the content width
  const diff = CONTENT_W - out.reduce((a, b) => a + b, 0);
  out[out.indexOf(Math.max(...out))] += diff;
  return out;
}

// Wide tables with few rows (one row per comparison, many statistics) are
// transposed so that each statistic becomes a row and the page stays legible.
function maybeTranspose(rows) {
  const ncol = rows[0].length, nrow = rows.length - 1;
  if (ncol <= 9 || nrow > 8) return rows;
  const head = ['Statistic', ...rows.slice(1).map((r, i) => {
    // label each data row by its non-numeric leading cells
    const lab = r.filter((c, j) => j < 3 && c !== '' && isNaN(Number(c)));
    return lab.length ? lab.join(', ') : `Row ${i + 1}`;
  })];
  const out = [head];
  for (let j = 0; j < ncol; j++) {
    const cells = rows.slice(1).map(r => r[j]);
    const isLabel = j < 3 && cells.every(c => c === '' || isNaN(Number(c)));
    if (isLabel) continue;
    out.push([prettyHeader(rows[0][j]), ...cells]);
  }
  out.transposed = true;
  return out;
}

function buildTable(rowsIn) {
  const rows = maybeTranspose(rowsIn);
  const cols = widthsFor(rows);
  return new Table({
    columnWidths: cols,
    width: { size: CONTENT_W, type: WidthType.DXA },
    rows: rows.map((r, i) => new TableRow({
      tableHeader: i === 0,
      children: r.map((c, j) => new TableCell({
        width: { size: cols[j], type: WidthType.DXA },
        shading: i === 0 ? { type: ShadingType.CLEAR, fill: 'F2F2F2' } : undefined,
        margins: { top: 50, bottom: 50, left: 90, right: 90 },
        children: [new Paragraph({
          spacing: { line: 220, before: 10, after: 10 },
          alignment: (i === 0 || j === 0) ? AlignmentType.LEFT : AlignmentType.CENTER,
          children: [new TextRun({
            text: i === 0 ? (rows.transposed ? c : prettyHeader(c)) : (c === '' || c === 'NA' ? '—' : c),
            bold: i === 0, font: FONT, size: 18
          })]
        })]
      }))
    }))
  });
}

const body = (t, opts = {}) => new Paragraph({
  spacing: { line: 276, after: opts.after === undefined ? 120 : opts.after },
  children: [new TextRun({ text: t, font: FONT, size: 22, italics: !!opts.italics })]
});

// inline markup: *italic*, **bold**
function runs(text, size = 22) {
  const out = [];
  const re = /(\*\*[^*]+\*\*|\*[^*]+\*)/g;
  let last = 0, m;
  while ((m = re.exec(text)) !== null) {
    if (m.index > last) out.push(new TextRun({ text: text.slice(last, m.index), font: FONT, size }));
    const tok = m[0];
    out.push(tok.startsWith('**')
      ? new TextRun({ text: tok.slice(2, -2), bold: true, font: FONT, size })
      : new TextRun({ text: tok.slice(1, -1), italics: true, font: FONT, size }));
    last = re.lastIndex;
  }
  if (last < text.length) out.push(new TextRun({ text: text.slice(last), font: FONT, size }));
  return out;
}
const prose = (t) => new Paragraph({ spacing: { line: 300, after: 140 }, children: runs(t) });
const heading = (t, level) => new Paragraph({
  heading: level === 1 ? HeadingLevel.HEADING_1 : HeadingLevel.HEADING_2,
  spacing: { before: level === 1 ? 0 : 200, after: 120, line: 276 }, keepNext: true,
  children: [new TextRun({ text: t, bold: true, font: FONT, size: level === 1 ? 28 : 24 })]
});

// JPEG pixel size, read from the SOF marker, to keep the aspect ratio.
function jpegSize(buf) {
  let i = 2;
  while (i < buf.length) {
    if (buf[i] !== 0xFF) { i++; continue; }
    const marker = buf[i + 1];
    const len = buf.readUInt16BE(i + 2);
    if (marker >= 0xC0 && marker <= 0xCF && ![0xC4, 0xC8, 0xCC].includes(marker))
      return { h: buf.readUInt16BE(i + 5), w: buf.readUInt16BE(i + 7) };
    i += 2 + len;
  }
  throw new Error('not a JPEG');
}

// ---- gather the tables ----
const manifest = JSON.parse(fs.readFileSync(path.join(SUP, 'manifest.json'), 'utf8'));
const tables = [{
  id: 'S1',
  title: 'STROBE checklist for this report',
  rows: readTsv(path.join(SOURCES, 'S1_strobe_checklist.tsv')),
  footnote: 'Page and line numbers should be added once the journal’s layout is applied; the column below names the section instead. Items marked not applicable are those that do not arise in a paired within-patient analysis with no time-to-event outcome.'
}].concat(manifest.map(m => ({
  id: m.id, title: m.title, footnote: m.footnote,
  rows: readTsv(path.join(SUP, m.file))
})));
if (CFG && process.argv[5]) {
  // 4th argument: write the tables that go to the Supplementary Dataset, relabelled, as JSON
  const ds = Object.keys(CFG.dataset).map(id => {
    const t = tables.find(x => x.id === id);
    return { id: CFG.dataset[id], title: fixTitle(t.title), footnote: relabel(t.footnote),
             rows: [t.rows[0].map(prettyHeader), ...t.rows.slice(1).map(r => r.map(relabel))] };
  });
  fs.writeFileSync(process.argv[5], JSON.stringify(ds));
  console.log(`dataset: ${ds.length} tables -> ${process.argv[5]}`);
}
if (CFG) {
  const keep = Object.keys(CFG.table);
  tables.splice(0, tables.length, ...keep.map(id => tables.find(t => t.id === id)));
  tables.forEach(t => { t.title = fixTitle(t.title); t.footnote = relabel(t.footnote); t.rows = t.rows.map(r => r.map(relabel)); t.id = CFG.table[t.id]; });
  TEXT.figures.forEach(f => { f.id = f.id.replace(/^S(\d)$/, '$1S'); f.title = fixTitle(f.title); f.legend = relabel(f.legend); });
  ['methods', 'results'].forEach(k => TEXT[k].forEach(sec => { sec[1] = sec[1].map(relabel); }));
}

const children = [];

// ---- title page ----
children.push(new Paragraph({
  spacing: { line: 276, after: 200 },
  children: [new TextRun({ text: 'Supplementary Material', bold: true, font: FONT, size: 32 })]
}));
children.push(body(MANUSCRIPT_TITLE, { italics: true, after: 240 }));
children.push(body(CFG && CFG.authors ? CFG.authors : '[Given name Surname], [Given name Surname], [Given name Surname]'));
// with a journal map the cover sheet holds only the title and the authors
if (!CFG) children.push(body('Correspondence: [Name], [email].', { after: 300 }));
if (!CFG) children.push(new Paragraph({
  spacing: { line: 276, after: 120 },
  children: [new TextRun({ text: 'Contents', bold: true, font: FONT, size: 24 })]
}));
const toc = (t) => CFG || children.push(new Paragraph({
  spacing: { line: 240, after: 40 },
  children: [new TextRun({ text: t, font: FONT, size: 22 })]
}));
toc('Supplementary Methods');
toc('Supplementary Results');
TEXT.figures.forEach(f => toc(`Figure ${f.id}. ${f.title}`));
tables.forEach(t => toc(`Table ${t.id}. ${t.title}`));
// (note removed: deleted by hand in the Word copy of 2026-12-14)

// ---- Supplementary Methods and Results ----
[['Supplementary Methods', TEXT.methods], ['Supplementary Results', TEXT.results]]
  .forEach(([title, sections]) => {
    // with a journal map the Results run on after the Methods (page limit)
    if (!CFG || title === 'Supplementary Methods') children.push(new Paragraph({ children: [new PageBreak()] }));
    else children.push(new Paragraph({ spacing: { before: 240 }, children: [] }));
    children.push(heading(title, 1));
    sections.forEach(([h, paras]) => {
      children.push(heading(h, 2));
      paras.forEach(p => children.push(prose(p)));
    });
  });
// (note removed: deleted by hand in the Word copy of 2026-12-14)

// ---- Supplementary Figures, one per page ----
TEXT.figures.forEach(f => {
  const buf = fs.readFileSync(path.join(PROJ, f.file));
  const { w, h } = jpegSize(buf);
  const maxW = 560, maxH = 420;                 // points-ish (docx uses px at 96 dpi)
  const scale = Math.min(maxW / w, maxH / h);
  children.push(new Paragraph({ children: [new PageBreak()] }));
  children.push(heading(`Figure ${f.id}. ${f.title}`, 2));
  children.push(new Paragraph({
    alignment: AlignmentType.CENTER, spacing: { after: 160 },
    children: [new ImageRun({ type: 'jpg', data: buf,
      transformation: { width: Math.round(w * scale), height: Math.round(h * scale) } })]
  }));
  children.push(new Paragraph({ spacing: { line: 260 }, children: runs(f.legend, 20) }));
});

// ---- one table per page (with a journal map: tables run on, to save pages) ----
tables.forEach((t, k) => {
  if (!CFG || k === 0) children.push(new Paragraph({ children: [new PageBreak()] }));
  else children.push(new Paragraph({ spacing: { before: 360 }, children: [] }));
  children.push(new Paragraph({
    heading: HeadingLevel.HEADING_2,
    spacing: { before: 0, after: 140, line: 276 },
    keepNext: true,
    children: [new TextRun({ text: `Table ${t.id}. ${t.title}`, bold: true, font: FONT, size: 24 })]
  }));
  children.push(buildTable(t.rows));
  if (t.footnote && t.footnote !== '') {
    children.push(new Paragraph({
      spacing: { before: 140, line: 240 },
      children: [new TextRun({ text: t.footnote, font: FONT, size: 18 })]
    }));
  }
});

const doc = new Document({
  creator: 'MicroNAV secondary analysis',
  title: 'Supplementary Material',
  styles: {
    default: {
      document: { run: { font: FONT, size: 22 }, paragraph: { spacing: { line: 276 } } },
      heading1: { run: { font: FONT, size: 28, bold: true },
        paragraph: { spacing: { before: 0, after: 120, line: 276 }, keepNext: true } },
      heading2: { run: { font: FONT, size: 24, bold: true },
        paragraph: { spacing: { before: 0, after: 140, line: 276 }, keepNext: true } }
    }
  },
  sections: [{
    properties: {
      page: {
        size: { width: 12240, height: 15840, orientation: PageOrientation.LANDSCAPE },
        margin: { top: 1440, right: 1440, bottom: 1440, left: 1440 }
      }
    },
    footers: { default: new Footer({ children: [new Paragraph({
      alignment: AlignmentType.CENTER, spacing: { line: 240 },
      children: [new TextRun({ children: CFG ? [PageNumber.CURRENT] : ['S', PageNumber.CURRENT], font: FONT, size: 20 })] })] }) },
    children
  }]
});

Packer.toBuffer(doc).then(buf => {
  fs.writeFileSync(OUT, buf);
  console.log(`written: ${OUT} (${(buf.length / 1024).toFixed(0)} KB)`);
  console.log(`${tables.length} tables: ${tables.map(t => t.id).join(', ')}; ${TEXT.figures.length} figure(s)`);
  const missing = tables.filter(t => !t.footnote || t.footnote === '').map(t => t.id);
  if (missing.length) console.warn('WARNING no footnote for:', missing.join(', '));
});
