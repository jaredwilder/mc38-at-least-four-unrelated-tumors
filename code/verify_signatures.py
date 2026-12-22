"""Conjecture 290: check the server's signature on every signed result in frozen/signed/.

Each receipt holds a `signed_result` and, inside it, a `signature` block (Ed25519). The signed bytes are the
canonical JSON of the result without its signature block: keys sorted, separators "," and ":", UTF-8, no floats.
The check has two parts and says which passed:
  1. hash   - sha256 of those bytes equals `signed_sha256` (standard library only);
  2. signed - the Ed25519 signature over those bytes verifies under the signer's public key in
              frozen/signed/signer_public_key.json (needs the `cryptography` package; skipped with a note if absent).
The public key was read on 2026-12-22 from the OracleHope server's own signer record for the two questions
(hypothesis-signers/ask_2b1e4b684b8a.json and ask_19c7e6e551c4.json).

Usage (from the vault root): verify_signatures.py > frozen/signature_check.txt
"""
import base64
import glob
import hashlib
import json
import sys

keys = {k["key_id"]: k for k in json.load(open("frozen/signed/signer_public_key.json", encoding="utf-8"))["keys"]}
try:
    from cryptography.exceptions import InvalidSignature
    from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey
    have = True
except ImportError:
    have = False
    print("note: the `cryptography` package is not installed, so only the hash is checked")
bad = n = 0
for path in sorted(glob.glob("frozen/signed/loop_*.json")):
    doc = json.load(open(path, encoding="utf-8"))
    name = path.replace("\\", "/").split("/")[-1]
    res = doc.get("signed_result")
    if not res:
        print("%s\tno signed result (state %s)" % (name, doc.get("state")))
        continue
    n += 1
    sig = res["signature"]
    payload = json.dumps({k: v for k, v in res.items() if k != "signature"}, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
    hash_ok = hashlib.sha256(payload).hexdigest() == sig["signed_sha256"]
    signed = "not checked"
    if have:
        try:
            Ed25519PublicKey.from_public_bytes(base64.b64decode(keys[sig["key_id"]]["public_key_b64"])).verify(base64.b64decode(sig["sig_b64"]), payload)
            signed = "verifies"
        except (InvalidSignature, KeyError, ValueError):
            signed = "DOES NOT VERIFY"
    ok = hash_ok and signed in ("verifies", "not checked")
    bad += not ok
    print("%s\t%s\t%s\tverdict %s\thash %s\tsignature %s\tkey %s" % (name, res["hypothesis_id"], res["estimate"], res["verdict"], "matches" if hash_ok else "DIFFERS", signed, sig["key_id"]))
print("signed results %d, failing %d" % (n, bad))
sys.exit(1 if bad else 0)
