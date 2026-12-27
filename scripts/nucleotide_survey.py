import json
import sys
import urllib.request

ENTRY = "https://data.rcsb.org/rest/v1/core/entry/%s"
SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
NUCLEOTIDES = ("ATP", "ANP", "AGS", "ACP", "APC", "ADP", "GTP", "GNP")
PTKA = ("MALRKNRGSRMQRNVIAMTEPKSLNSEQYRTIRTNIEFASVDRQMKSVMITSACPGEGKS"
        "TTAANLAVVFAQQGKKVLLIDADLRKPTVHTAFFLENTVGLTSVLLKKSSMEQAVQASNE"
        "KHLDVLTSGPIPPNPAELLSSKWMKELAYEACAAYDMVIFDTPPILAVADAQILGNVADG"
        "SVLVISSGKTEKEQAAKAKEALATCKSKLLGAIMNGKKLSKHSEYGYYGTKDNFMQK")


def fetch(url, payload=None):
    if payload is None:
        request = urllib.request.Request(url, headers={
            "User-Agent": "research-client"})
    else:
        request = urllib.request.Request(
            url, data=json.dumps(payload).encode(),
            headers={"Content-Type": "application/json",
                     "User-Agent": "research-client"})
    return json.load(urllib.request.urlopen(request, timeout=60))


def search(identity):
    payload = {
        "query": {"type": "terminal", "service": "sequence",
                  "parameters": {"evalue_cutoff": 1,
                                 "identity_cutoff": identity,
                                 "sequence_type": "protein",
                                 "value": PTKA}},
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 200},
                            "results_content_type": ["experimental"]}}
    data = fetch(SEARCH, payload)
    return [row["identifier"] for row in data.get("result_set", [])]


def describe(code):
    data = fetch(ENTRY % code)
    info = data["rcsb_entry_info"]
    bound = info.get("nonpolymer_bound_components") or []
    found = []
    for name in bound:
        if name in NUCLEOTIDES:
            found.append(name)
    return (code, info.get("deposited_polymer_entity_instance_count"),
            ",".join(found) if found else "-",
            data["struct"]["title"][:44])


if __name__ == "__main__":
    identity = float(sys.argv[1]) if len(sys.argv) > 1 else 0.25
    codes = search(identity)
    print("hits", len(codes))
    print("%-6s %6s %-10s %s" % ("entry", "chains", "nucleotide", "title"))
    for code in codes:
        row = describe(code)
        print("%-6s %6s %-10s %s" % row)
