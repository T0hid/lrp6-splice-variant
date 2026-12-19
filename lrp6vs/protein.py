"""LRP6 protein annotation from UniProt: sequence, domains, disulfides, glycosylation sites."""

from __future__ import annotations

from dataclasses import dataclass, field

from .utils import read_json, require


@dataclass
class ProteinInfo:
    accession: str
    sequence: str
    domains: dict = field(default_factory=dict)        # name -> (start, end), 1-based inclusive
    disulfide_pairs: list = field(default_factory=list)
    glyco_sites: set = field(default_factory=set)       # annotated N-linked glycosylation (Asn positions)
    glyco_evidence: dict = field(default_factory=dict)  # Asn position -> UniProt evidence codes
    extracellular: tuple = (0, 0)

    def domain_of(self, pos: int) -> str:
        for name, (s, e) in self.domains.items():
            if s <= pos <= e:
                return name
        return "linker"

    def disulfide_cys(self) -> set:
        return {p for pair in self.disulfide_pairs for p in pair}

    def is_extracellular(self, pos: int) -> bool:
        return self.extracellular[0] <= pos <= self.extracellular[1]

    def ref_matches(self, ref: str, pos: int) -> bool:
        return 1 <= pos <= len(self.sequence) and self.sequence[pos - 1] == ref


def _loc(f):
    return int(f["location"]["start"]["value"]), int(f["location"]["end"]["value"])


def load_protein(cfg) -> ProteinInfo:
    """Read UniProt JSON and define LRP6 structural units.

    E1..E4 = beta-propeller n plus the EGF-like domain that follows it (the
    standard 'E1-E4' units in LRP5/6 structural papers). LA = the three LDL
    receptor class A modules. TM = transmembrane helix. CYTO = cytoplasmic tail.
    """
    entry = read_json(require(cfg.raw("uniprot.json"), "download"))
    seq = entry["sequence"]["value"]
    info = ProteinInfo(accession=entry["primaryAccession"], sequence=seq)
    propellers, egfs, la = {}, {}, []
    for f in entry.get("features", []):
        t, d = f["type"], (f.get("description") or "")
        if t == "Region" and d.startswith("Beta-propeller"):
            propellers[int(d.split()[-1])] = _loc(f)
        elif t == "Domain" and d.startswith("EGF-like"):
            egfs[int(d.split()[-1])] = _loc(f)
        elif t == "Domain" and d.startswith("LDL-receptor class A"):
            la.append(_loc(f))
        elif t == "Signal":
            info.domains["SP"] = _loc(f)
        elif t == "Transmembrane":
            info.domains["TM"] = _loc(f)
        elif t == "Topological domain" and d == "Cytoplasmic":
            info.domains["CYTO"] = _loc(f)
        elif t == "Topological domain" and d == "Extracellular":
            info.extracellular = _loc(f)
        elif t == "Disulfide bond":
            s, e = _loc(f)
            if s != e:
                info.disulfide_pairs.append((s, e))
        elif t == "Glycosylation" and "N-linked" in d:
            info.glyco_sites.add(_loc(f)[0])
            info.glyco_evidence[_loc(f)[0]] = ",".join(e.get("evidenceCode", "") for e in f.get("evidences", []))
    for n in sorted(propellers):
        start = propellers[n][0]
        end = egfs[n][1] if n in egfs else propellers[n][1]
        info.domains[f"E{n}"] = (start, end)
    if la:
        info.domains["LA"] = (min(s for s, _ in la), max(e for _, e in la))
    return info


def sequon_positions(seq: str) -> set:
    """Asn positions (1-based) in an N-x-S/T motif (x not Pro)."""
    out = set()
    for i in range(len(seq) - 2):
        if seq[i] == "N" and seq[i + 1] != "P" and seq[i + 2] in "ST":
            out.add(i + 1)
    return out


def mutate(seq: str, pos: int, alt: str) -> str:
    return seq[:pos - 1] + alt + seq[pos:]


def glyco_change(info: ProteinInfo, pos: int, alt: str) -> tuple[int, int]:
    """(loss, gain) of an N-glycosylation motif caused by the substitution.

    loss = an annotated glycosylated Asn loses its N-x-S/T motif.
    gain = a new N-x-S/T motif appears in the extracellular part.
    """
    seq = info.sequence
    before, after = sequon_positions(seq), sequon_positions(mutate(seq, pos, alt))
    loss = int(any(n in info.glyco_sites for n in before - after))
    gain = int(any(info.is_extracellular(n) for n in after - before))
    return loss, gain


def deletion_glyco_change(info: ProteinInfo, removed: set) -> tuple[list, list]:
    """N-x-S/T motifs lost and gained at the junction that an in-frame deletion creates.

    A kept Asn loses its motif when the residues after it are replaced by those after the
    deleted block. Positions are in wild-type numbering; each lost motif is returned with
    its wild-type and variant tripeptides.
    """
    seq = info.sequence
    keep = [p for p in range(1, len(seq) + 1) if p not in removed]
    var = "".join(seq[p - 1] for p in keep)
    to_wt = dict(enumerate(keep, start=1))
    to_var = {p: i for i, p in to_wt.items()}
    before, after = sequon_positions(seq), {to_wt[n] for n in sequon_positions(var)}
    lost = [{"asn": n, "annotated_site": n in info.glyco_sites,
             "uniprot_evidence": info.glyco_evidence.get(n, ""),
             "motif_wild_type": seq[n - 1:n + 2],
             "motif_variant": var[to_var[n] - 1:to_var[n] + 2]}
            for n in sorted(before - after) if n not in removed]
    return lost, sorted(after - before)
