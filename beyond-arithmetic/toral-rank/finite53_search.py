"""Find the multipliers for finite53_check.py. Requires SciPy and NumPy."""
import base64
import json
import lzma
from textwrap import wrap

from finite49_search import search
from finite53_check import CERTIFICATE, R, check, systems, verify


def main():
    cuts, records = {}, {}
    for label, names, rows, obj, upper in systems():
        check(label not in records, label)
        records[label] = search(R, label, names, rows, obj, upper, cuts)
    check(all(records.values()), 'not all searches succeeded')
    packed = lzma.compress(json.dumps(records, separators=(',', ':')).encode('ascii'))
    CERTIFICATE.write_text('\n'.join(wrap(base64.b85encode(packed).decode('ascii'), width=100))+'\n')
    verify()


if __name__ == '__main__':
    main()
