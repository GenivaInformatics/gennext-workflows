"""Compare two bpview output sets of one sample, e.g. a release candidate against the running image.

Run: python tests/compare_outputs.py DIR_A DIR_B SAMPLE_ID   (needs pysam; reads DIR/SAMPLE_ID_bpview.*)

  .fa .fa.fai .bed(.gz/.tbi) .gtf(.gz/.tbi)   byte-identical
  .events.json                                 equal once bpview_version is dropped
  .bam                                         header equal without @PG (it holds the command line); records
                                               equal in file order, or else at least as a multiset

Before 0.5.0 the BAM's order among records at the same position depended on PYTHONHASHSEED, so against
0.4.x expect "ordered differ; multiset identical". Exit status 0 when everything but that order matches.
"""
import filecmp
import json
import sys

import pysam


def main(a, b, sample):
    pa, pb = f"{a}/{sample}_bpview", f"{b}/{sample}_bpview"
    ok = True
    for ext in (".fa", ".fa.fai", ".bed", ".bed.gz", ".bed.gz.tbi", ".gtf", ".gtf.gz", ".gtf.gz.tbi"):
        same = filecmp.cmp(pa + ext, pb + ext, shallow=False)
        ok &= same
        print(f"{ext:13s} {'bytes-identical' if same else 'DIFFERENT'}")
    ja, jb = json.load(open(pa + ".events.json")), json.load(open(pb + ".events.json"))
    va, vb = ja.pop("bpview_version"), jb.pop("bpview_version")
    same = ja == jb
    ok &= same
    print(f"{'.events.json':13s} {'identical' if same else 'DIFFERENT'} apart from bpview_version ({va} / {vb}); "
          f"{ja['n_events']} events")
    with pysam.AlignmentFile(pa + ".bam") as ha, pysam.AlignmentFile(pb + ".bam") as hb:
        da, db = ha.header.to_dict(), hb.header.to_dict()
        da.pop("PG", None)
        db.pop("PG", None)
        same = da == db
        ok &= same
        print(f"{'.bam header':13s} {'identical' if same else 'DIFFERENT'} apart from @PG")
        ra, rb = [r.to_string() for r in ha], [r.to_string() for r in hb]
    ordered, multiset = ra == rb, sorted(ra) == sorted(rb)
    ok &= multiset
    print(f"{'.bam records':13s} {len(ra)} / {len(rb)}; ordered {'identical' if ordered else 'differ'}; "
          f"multiset {'identical' if multiset else 'DIFFERENT'}")
    print("RESULT", "SAME" if ok else "DIFFERENT", "(records in the same order)" if ok and ordered else "")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:4]))
