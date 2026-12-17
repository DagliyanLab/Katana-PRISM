import { describe, expect, it } from "vitest";
import { displayModuleName } from "./branding";

describe("Katana-Splice-Network public naming", () => {
  it("renames public legacy labels", () => {
    expect(displayModuleName("CoSplice / Katana-CoSplice / Katana-Splice")).toBe("SpliceLink / SpliceLink / SpliceLink");
  });
  it("preserves durable identifiers and comparator names", () => {
    const original = "CoSplicEx __EXTERNAL_COSPLICELINK_PEER__ programs.cosplice 15_CoSplice CoSpliceConfig";
    expect(displayModuleName(original)).toBe(original);
  });
  it("is idempotent and preserves paths and CLI aliases", () => {
    const title = "Katana-Splice-Network / CoSplice complete results";
    expect(displayModuleName(displayModuleName(title))).toBe("SpliceLink / SpliceLink complete results");
    const paths = String.raw`E:/results/Katana-Splice/CoSplice.tsv E:\results\CoSplice\tables katana-splice`;
    expect(displayModuleName(paths)).toBe(paths);
  });
});
