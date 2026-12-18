// The figure as a PDF file, written by hand: one page, shapes as vectors, text as text in the
// Helvetica faces every PDF reader has (no font is embedded). Also the resolution stamp of a PNG.
import { textWidth } from "./metrics.mjs";
import { SYMBOL } from "./metrics.mjs";

// Characters of the PDF text encoding (WinAnsi) that are not at their Unicode position.
const WIN = { "\u20ac": 128, "\u201a": 130, "\u0192": 131, "\u201e": 132, "\u2026": 133, "\u2020": 134, "\u2021": 135, "\u02c6": 136,
              "\u2030": 137, "\u0160": 138, "\u2039": 139, "\u0152": 140, "\u017d": 142, "\u2018": 145, "\u2019": 146, "\u201c": 147,
              "\u201d": 148, "\u2022": 149, "\u2013": 150, "\u2014": 151, "\u02dc": 152, "\u2122": 153, "\u0161": 154, "\u203a": 155,
              "\u0153": 156, "\u017e": 158, "\u0178": 159 };

const n = v => String(Math.round(v * 100) / 100);

const winAnsi = ch => { const c = ch.codePointAt(0); return (c >= 32 && c <= 126) || (c >= 160 && c <= 255) ? c : WIN[ch]; };

// Text as PDF operators. Greek letters are set in Symbol, the rest in the given Helvetica face;
// a character neither has becomes "?" (pdfMisses names those).
function pdfText(s, font, size) {
  let out = "", hex = "", greek = false;
  const flush = () => { if (hex) out += `/${greek ? "F5" : font} ${n(size)} Tf\n<${hex}> Tj\n`; hex = ""; };
  for (const ch of String(s)) {
    const g = SYMBOL[ch];
    if ((g !== undefined) !== greek) { flush(); greek = g !== undefined; }
    hex += (g ?? winAnsi(ch) ?? 63).toString(16).padStart(2, "0");
  }
  flush();
  return out;
}

// The characters of the figure's text that a PDF cannot write, each once.
export function pdfMisses(fig) {
  const seen = new Set(), walk = items => items.forEach(it => {
    if (it.t === "clip") walk(it.items);
    else if (it.t === "text") for (const ch of String(it.s)) if (SYMBOL[ch] === undefined && winAnsi(ch) === undefined) seen.add(ch);
  });
  walk(fig.items);
  return [...seen].join("");
}

function rgb(color) {
  let h = String(color).replace("#", "");
  if (h.length === 3) h = h.replace(/./g, "$&$&");
  return [0, 2, 4].map(k => n(parseInt(h.slice(k, k + 2), 16) / 255)).join(" ");
}

// An SVG path (the commands the figure uses: M L H V C Z and their relative forms) as PDF operators.
function pdfPath(d) {
  const tokens = String(d).match(/[A-Za-z]|-?\d*\.?\d+(?:e-?\d+)?/g) ?? [];
  let i = 0, x = 0, y = 0, x0 = 0, y0 = 0, cmd = "", out = "";
  const num = () => +tokens[i++];
  while (i < tokens.length) {
    if (/[A-Za-z]/.test(tokens[i])) cmd = tokens[i++];
    const rel = cmd === cmd.toLowerCase(), ox = rel ? x : 0, oy = rel ? y : 0;
    switch (cmd.toUpperCase()) {
      case "M": x = ox + num(); y = oy + num(); x0 = x; y0 = y; out += `${n(x)} ${n(y)} m\n`; cmd = rel ? "l" : "L"; break;
      case "L": x = ox + num(); y = oy + num(); out += `${n(x)} ${n(y)} l\n`; break;
      case "H": x = ox + num(); out += `${n(x)} ${n(y)} l\n`; break;
      case "V": y = oy + num(); out += `${n(x)} ${n(y)} l\n`; break;
      case "C": {
        const p = [num(), num(), num(), num(), num(), num()].map((v, k) => v + (k % 2 ? oy : ox));
        out += p.map(n).join(" ") + " c\n"; x = p[4]; y = p[5]; break;
      }
      case "Z": out += "h\n"; x = x0; y = y0; cmd = ""; break;
      default: i++;                                  // a command the figure never writes
    }
  }
  return out;
}

// opts.code: the view code, kept in the file's Subject field.
export function toPDF(fig, opts = {}) {
  const alphas = [];
  const alpha = a => { let k = alphas.indexOf(a); if (k < 0) k = alphas.push(a) - 1; return `/G${k} gs\n`; };
  const draw = items => items.map(it => {
    if (it.t === "clip") return `q\n${n(it.x)} ${n(it.y)} ${n(it.w)} ${n(it.h)} re W n\n${draw(it.items)}Q\n`;
    if (it.t === "text") {
      const w = it.anchor === "middle" || it.anchor === "end" ? textWidth(it.s, it.size, { bold: it.bold }) : 0;
      const x = it.x - (it.anchor === "middle" ? w / 2 : it.anchor === "end" ? w : 0);
      const font = it.bold ? (it.italic ? "F4" : "F2") : it.italic ? "F3" : "F1";
      return `q\n${rgb(it.fill ?? "#000")} rg\nBT\n1 0 0 -1 ${n(x)} ${n(it.y)} Tm\n${pdfText(it.s, font, it.size)}ET\nQ\n`;
    }
    const fill = it.fill && it.fill !== "none", stroke = !!it.stroke;
    if (!fill && !stroke) return "";
    return "q\n" + (it.fo != null && it.fo < 1 ? alpha(it.fo) : "") + (fill ? `${rgb(it.fill)} rg\n` : "") +
           (stroke ? `${rgb(it.stroke)} RG\n${n(it.sw ?? 1)} w\n` : "") + (it.dash ? `[${it.dash}] 0 d\n1 J\n` : "") +
           pdfPath(it.d) + (fill && stroke ? "B" : fill ? "f" : "S") + "\nQ\n";
  }).join("");
  const W = n(fig.w), H = n(fig.h);
  const content = `1 0 0 -1 0 ${H} cm\nq\n1 1 1 rg\n0 0 ${W} ${H} re f\nQ\n` + draw(fig.items);
  const faces = ["Helvetica", "Helvetica-Bold", "Helvetica-Oblique", "Helvetica-BoldOblique"];
  const safe = s => String(s).replace(/[^\x20-\x7e]/g, "?").replace(/[\\()]/g, "\\$&");
  const objects = [
    "<< /Type /Catalog /Pages 2 0 R >>",
    "<< /Type /Pages /Kids [3 0 R] /Count 1 >>",
    `<< /Type /Page /Parent 2 0 R /MediaBox [0 0 ${W} ${H}] /Contents 4 0 R /Group << /Type /Group /S /Transparency /CS /DeviceRGB >> ` +
      `/Resources << /Font << ${[...faces, "Symbol"].map((_, k) => `/F${k + 1} ${5 + k} 0 R`).join(" ")} >> ` +
      `/ExtGState << ${alphas.map((a, k) => `/G${k} << /Type /ExtGState /ca ${n(a)} >>`).join(" ")} >> >> >>`,
    `<< /Length ${content.length} >>\nstream\n${content}\nendstream`,
    ...faces.map(face => `<< /Type /Font /Subtype /Type1 /BaseFont /${face} /Encoding /WinAnsiEncoding >>`),
    "<< /Type /Font /Subtype /Type1 /BaseFont /Symbol >>",
    `<< /Title (PhyloWeave microsynteny) /Creator (PhyloWeave) /Producer (PhyloWeave)${opts.code ? ` /Subject (${safe(opts.code)})` : ""} >>`,
  ];
  let file = "%PDF-1.4\n%\u00e2\u00e3\u00cf\u00d3\n";
  const offsets = objects.map((body, k) => { const at = file.length; file += `${k + 1} 0 obj\n${body}\nendobj\n`; return at; });
  const xref = file.length;
  file += `xref\n0 ${objects.length + 1}\n0000000000 65535 f \n` + offsets.map(o => String(o).padStart(10, "0") + " 00000 n \n").join("") +
          `trailer\n<< /Size ${objects.length + 1} /Root 1 0 R /Info ${objects.length} 0 R >>\nstartxref\n${xref}\n%%EOF\n`;
  return Uint8Array.from(file, ch => ch.charCodeAt(0));      // every character is one byte
}

// A PNG with its resolution written in (a pHYs chunk after the header), so that programs place
// it at the right size. Bytes that are not a PNG, or already carry a resolution, come back as given.
export function pngDpi(bytes, dpi) {
  const sig = [137, 80, 78, 71, 13, 10, 26, 10];
  if (bytes.length < 33 || sig.some((b, k) => bytes[k] !== b)) return bytes;
  const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
  for (let at = 8; at + 8 <= bytes.length; at += 12 + view.getUint32(at)) {
    const type = String.fromCharCode(...bytes.subarray(at + 4, at + 8));
    if (type === "pHYs") return bytes;
    if (type === "IDAT") break;
  }
  const chunk = new Uint8Array(21), c = new DataView(chunk.buffer), perMeter = Math.round(dpi / 0.0254);
  c.setUint32(0, 9);
  chunk.set([112, 72, 89, 115], 4);                    // "pHYs"
  c.setUint32(8, perMeter);
  c.setUint32(12, perMeter);
  chunk[16] = 1;                                       // the unit is the meter
  let crc = 0xffffffff;
  for (let k = 4; k < 17; k++) {
    crc ^= chunk[k];
    for (let b = 0; b < 8; b++) crc = crc & 1 ? (crc >>> 1) ^ 0xedb88320 : crc >>> 1;
  }
  c.setUint32(17, (crc ^ 0xffffffff) >>> 0);
  const out = new Uint8Array(bytes.length + 21);
  out.set(bytes.subarray(0, 33));
  out.set(chunk, 33);
  out.set(bytes.subarray(33), 54);
  return out;
}
