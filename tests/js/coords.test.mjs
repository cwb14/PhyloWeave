import test from "node:test";
import assert from "node:assert/strict";
import { parseRegion, formatRegion } from "../../src/phyloweave/viewer/coords.mjs";

test("a typed region is 1-based inclusive and becomes 0-based half-open", () => {
  assert.deepEqual(parseRegion("chr1:1,001-2,000"), { seq: "chr1", start: 1000, end: 2000 });
  assert.deepEqual(parseRegion(" chr1:1-1 "), { seq: "chr1", start: 0, end: 1 });
  assert.equal(formatRegion("chr1", 1000, 2000), "chr1:1,001-2,000");
  assert.deepEqual(parseRegion(formatRegion("Brap_chr10A", 18122665, 18126976)),
                   { seq: "Brap_chr10A", start: 18122665, end: 18126976 });
});

test("sequence names may hold colons and dashes: the region is read from the right", () => {
  assert.deepEqual(parseRegion("chr1-A:5-10"), { seq: "chr1-A", start: 4, end: 10 });
  assert.deepEqual(parseRegion("s:1:5-10"), { seq: "s:1", start: 4, end: 10 });
  assert.deepEqual(parseRegion("chr1:5..10"), { seq: "chr1", start: 4, end: 10 });
});

test("what is not a region is not guessed at", () => {
  for (const text of ["chr1:20-10", "chr1", "", "chr1:0-10", "chr1:a-b", ":5-10", "AT5G10140"])
    assert.equal(parseRegion(text), null, text);
});
