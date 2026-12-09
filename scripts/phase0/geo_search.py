"""Search GEO (gds) for spatial-transcriptomic series on AD / CAA / tauopathy (run 2026-12-09).
Usage: python3 -I geo_search.py <out.json>"""
import sys, json, time, urllib.request, urllib.parse
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
Q = ('(alzheimer*[All Fields] OR "amyloid angiopathy"[All Fields] OR tauopathy[All Fields] OR PSP[All Fields]) AND '
     '(xenium[All Fields] OR "visium hd"[All Fields] OR cosmx[All Fields] OR merfish[All Fields] OR "spatial transcriptomics"[All Fields] '
     'OR "spatial transcriptomic"[All Fields] OR "stereo-seq"[All Fields] OR "slide-seq"[All Fields] OR visium[All Fields]) AND gse[Entry Type]')
get = lambda u: urllib.request.urlopen(u, timeout=60).read()
ids = json.loads(get(E + "esearch.fcgi?db=gds&retmax=500&retmode=json&term=" + urllib.parse.quote(Q)))["esearchresult"]["idlist"]
out = []
for i in range(0, len(ids), 100):
    s = json.loads(get(E + "esummary.fcgi?db=gds&retmode=json&id=" + ",".join(ids[i:i + 100])))["result"]
    out += [dict(acc=s[k]["accession"], date=s[k]["pdat"], taxon=s[k]["taxon"], n=s[k]["n_samples"], gpl=s[k]["gpl"],
                 title=s[k]["title"], pmids=s[k].get("pubmedids", [])) for k in s["uids"]]
    time.sleep(0.4)
json.dump(out, open(sys.argv[1], "w"), indent=1)
print(len(out), "series;", sum("sapiens" in o["taxon"] for o in out), "human")
