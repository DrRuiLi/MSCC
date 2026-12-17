"""Call RXNMapper in the lirui_rxnmapper environment."""

import json
import sys

from rxnmapper import RXNMapper


def map_one(mapper, smiles):
    if not isinstance(smiles, str) or len(smiles) > 511:
        return {"mapped_rxn": None, "confidence": None, "error": "Reaction SMILES must be one string of at most 511 characters."}
    try:
        result = mapper.get_attention_guided_atom_maps(
            [smiles],
            canonicalize_rxns=False,
            detailed_output=False,
        )[0]
    except Exception as exc:
        return {"mapped_rxn": None, "confidence": None, "error": str(exc)}
    confidence = result.get("confidence")
    mapped = result.get("mapped_rxn")
    if not mapped:
        return {"mapped_rxn": None, "confidence": None, "error": "RXNMapper did not return a mapped reaction."}
    return {
        "mapped_rxn": mapped,
        "confidence": None if confidence is None else float(confidence),
        "error": None,
    }


def main():
    request = json.load(sys.stdin)
    mapper = RXNMapper()
    if "reactions" in request:
        payload = []
        for item in request["reactions"]:
            one = map_one(mapper, item.get("smiles"))
            one["id"] = item.get("id")
            payload.append(one)
            print(item.get("id"), file=sys.stderr, flush=True)
        json.dump(payload, sys.stdout)
        return
    one = map_one(mapper, request.get("smiles"))
    if one["error"]:
        raise ValueError(one["error"])
    json.dump({"mapped_rxn": one["mapped_rxn"], "confidence": one["confidence"]}, sys.stdout)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        sys.stderr.write(str(exc) + "\n")
        sys.exit(1)
