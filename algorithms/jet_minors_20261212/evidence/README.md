# Exact trace certificates

Each group produced one byte-identical text certificate in all three measured invocations. The [decoder](../PROOF.md) gives the complete determinant expressions, row and column order, native signs and quotient maps. The archive includes the raw trace bases, finite relation generators or evaluation directions, split columns, Cartan restriction support and all decisive pivot sets. SU3 also includes the full proper-factor calculation and the 33 integral graded Cartan product vectors.

| Group | Source release | Decoded bytes | Cycle index | Executable SHA-256 |
|---|---|---:|---:|---|
| Sp3 | d9467687c26d1f970eac3e4b2d5bdad19cbc32b2 | 1617064 | 2476 | 52f798a017dae1ee7b6dc5fe4ceb3a1d2165530b4f9fcf6e00b56f215828ffe6 |
| SU3 | 8217d90175cbc1ac6badedb50161ec872f230aa1 | 6259992 | 978 | fef976448dd23cef9565972d45ab681bf33fd758b34505765c5ced1804f29b13 |

Use a new directory and Python with assertions enabled.

~~~sh
python3 -B unpack.py /tmp/jet-certificates
cmp /tmp/jet-certificates/Sp3/certificate.txt /tmp/sp3-1/work/certificate.txt
cmp /tmp/jet-certificates/SU3/certificate.txt /tmp/su3-1/work/certificate.txt
~~~

For each group, concatenate the numbered base64 parts, decode once and decompress the XZ stream. The supplied reader checks per-part and overall SHA-256 hashes in index.json, packet dimensions, native column indices, pivot counts and quotient arithmetic. Scientific construction and independent determinant checks are inside each timed executable. This reader only checks the published representation. To reproduce those executions see [Sp3](../README.md) and the [SU3 supplement](../su_acceleration/README.md).
