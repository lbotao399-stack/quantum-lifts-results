# Reproducing the connected calculation

[Result](README.md) · [Inputs](inputs.sha256) · [Exact output](receipt.txt) · [Physical current and contour checks](../ward/CHECKS.md)

With assertions enabled, Python 3.13 and python-flint, run from the repository root.

```sh
python3 -B algorithms/quantum_fortuity_20261224/ward/verify.py --check
python3 -B algorithms/quantum_fortuity_20261224/connected/verify.py --check
```

The second command validates the thirty pinned inputs including all new modules. Omit `--check` to print the full transcript. The two calculations share the underlying trace normal form and split. The connected calculation includes charged factors of the ungauged parent.

* [columns.py](columns.py) gives the separated formulas and tests the exact symmetries, tree equations of the inputs and lengths of the lists.
* [factor_spaces.py](factor_spaces.py) enumerates all binary channels at finite and higher colour. It checks the tree dimensions against signed permutation characters, including the charged alternatives at levels six and nine.
* [lower_factors.py](lower_factors.py) keeps the full incoming span, solves the triangular equations and checks the proposed limiting bases with translations included.
* [joint.py](joint.py) compares simultaneous ranks with the independent generator of [all ordinary binary products](../products18.py). Each output tuple gives a state upper bound followed by the numbers of common products, common primitive, extra protected products, additional possible products and nested states. It tests both ranks of the entire $t=3$ space against the actual derivative columns.
* [matter.py](matter.py) checks both traceless Wick algorithms for every retained pair and performs the exact minimizations. [fierz.py](fierz.py) uses no permutation deletion.

The calculations verify the rational identities. The physical implications use [the specified weak-ray assumptions](README.md#scope). The upper and lower bounds leave three potential additional lower directions and six further possible primary directions outside the joint list undecided.
