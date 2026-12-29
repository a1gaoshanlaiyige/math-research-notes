"""可选的浮点搜索。仅当所有分支通过整数检查时才写入证书。"""
import base64
import json
import lzma
from textwrap import wrap

from finite49_search import search
from moving54_check import CERT, R, check, systems, verify


def main():
    records, cuts = {}, {}
    for label, names, rows, obj, upper in systems():
        check(label not in records, label)
        records[label] = search(R, label, names, rows, obj, upper, cuts)
    check(all(records.values()), "not all searches succeeded")
    packed = lzma.compress(json.dumps(records, separators=(',', ':')).encode('ascii'))
    CERT.write_text('\n'.join(wrap(base64.b85encode(packed).decode('ascii'), width=100))+'\n')
    verify()


if __name__ == "__main__":
    main()
