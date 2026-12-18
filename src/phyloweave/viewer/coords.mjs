// Regions as people type them. Inside the viewer every coordinate is 0-based and half-open,
// as in PhyloWeave's tables and in BED. A typed region is 1-based and inclusive, as in IGV
// and samtools: chr1:1,001-2,000 is the 1,000 bases from 0-based 1000 up to (not including) 2000.

export function parseRegion(text) {
  // read from the right, so that sequence names may hold ':' and '-'
  const m = /^(.+):([\d,]+)(?:-|\.\.)([\d,]+)$/.exec(String(text).trim());
  if (!m) return null;
  const a = Number(m[2].replace(/,/g, "")), b = Number(m[3].replace(/,/g, ""));
  if (!Number.isInteger(a) || !Number.isInteger(b) || a < 1 || b < a) return null;
  return { seq: m[1].trim(), start: a - 1, end: b };
}

export function formatRegion(seq, start, end) {
  return `${seq}:${(start + 1).toLocaleString("en-US")}-${end.toLocaleString("en-US")}`;
}

// A stretch as it is written beside a row: "3.11\u20133.25 Mb", in kb below 1 Mb, with as many
// decimals as it takes to tell the two ends apart.
export function formatSpan(start, end) {
  const [unit, size, least] = end >= 1e6 ? ["Mb", 1e6, 2] : ["kb", 1e3, 1];
  for (let d = least; ; d++) {
    const a = (start / size).toFixed(d), b = (end / size).toFixed(d);
    if (a !== b || d === least + 2) return `${a}\u2013${b} ${unit}`;
  }
}
