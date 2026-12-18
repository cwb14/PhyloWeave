// The figure's drawing items as SVG text. The same text is shown on the page and saved as a file.

export const FONT = "Arial, 'Liberation Sans', Helvetica, sans-serif";
export const escapeXml = s => String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
const num = v => String(Math.round(v * 100) / 100);

// opts.interactive: genes and ribbons carry data-id and data-g for the page; opts.code: the view
// code, kept in the file so the figure can be redrawn.
export function toSVG(fig, opts = {}) {
  let clips = 0;
  const attr = (k, v) => v == null || v === "" ? "" : ` ${k}="${escapeXml(v)}"`;
  const draw = items => items.map(it => {
    if (it.t === "clip") {
      const id = "pw-clip-" + clips++;
      return `<clipPath id="${id}"><rect x="${num(it.x)}" y="${num(it.y)}" width="${num(it.w)}" height="${num(it.h)}"/></clipPath>` +
             `<g clip-path="url(#${id})">${draw(it.items)}</g>`;
    }
    const live = opts.interactive ? attr("data-id", it.part ? null : it.gene) + attr("data-g", it.grp) + attr("data-role", it.role) + attr("data-f", it.feat) : "";
    const tip = opts.interactive && it.tip ? `<title>${escapeXml(it.tip)}</title>` : "";
    if (it.t === "text")
      return `<text x="${num(it.x)}" y="${num(it.y)}" font-size="${num(it.size)}"` + attr("text-anchor", it.anchor && it.anchor !== "start" ? it.anchor : null) +
             attr("font-weight", it.bold ? "bold" : null) + attr("font-style", it.italic ? "italic" : null) +
             attr("fill", it.fill ?? "#000") + live + `>${escapeXml(it.s)}</text>`;
    // a wide, unseen copy of a tree branch, so that the thin line is easy to click
    const handle = opts.interactive && it.node ? `<path d="${it.d}" fill="none" stroke="#000" stroke-opacity="0" stroke-width="7"` + attr("data-node", it.node) + "/>" : "";
    return `<path d="${it.d}"` + attr("fill", it.fill ?? "none") + attr("fill-opacity", it.fo) + attr("stroke", it.stroke) +
           attr("stroke-width", it.stroke ? num(it.sw ?? 1) : null) + attr("stroke-dasharray", it.dash) +
           attr("stroke-linecap", it.dash ? "round" : null) + live + (tip ? `>${tip}</path>` : "/>") + handle;
  }).join("");
  const size = opts.interactive ? "" : ` width="${num(fig.w)}pt" height="${num(fig.h)}pt"`;
  return `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${num(fig.w)} ${num(fig.h)}"${size} font-family="${FONT}">` +
         (opts.code ? `<metadata>${escapeXml(opts.code)}</metadata>` : "") +
         `<rect width="${num(fig.w)}" height="${num(fig.h)}" fill="#fff"/>` + draw(fig.items) + "</svg>";
}
