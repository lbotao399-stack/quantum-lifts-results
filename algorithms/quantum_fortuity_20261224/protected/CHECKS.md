# Reproduce the flavour calculation

[Statement](README.md) · [General proof](PROOF.md) · [Pencil](PENCIL.md) · [Index](PHYSICAL.md) · [Input hashes](inputs.sha256) · [Output](receipt.txt)

Use a full checkout with Python 3.13 and python-flint. From the repository root run

~~~sh
python3 -B algorithms/quantum_fortuity_20261224/protected/verify.py --check
~~~

[The verifier](verify.py) checks every pinned input and compares the complete deterministic output with the receipt. Omit `--check` to print the calculations. The source equations and the dual tests use independent code paths.

| Test | What is checked |
|---|---|
| [covariant.py](covariant.py) | Ten polarizations of the characteristic equation, all 90 coefficients of its derivative, eight sources and the ordered corrections |
| [general.py](general.py) | Two functionals on the dotted output, the double-trace component on every source and every cubic coefficient, and both orbit dimensions at ten potentials |
| [operators.py](operators.py) | Shorter pure-cube representatives and the effect of allowing the gauge antifield in a primitive for a boundary |
| [pencil.py](pencil.py) | Polynomial diagonalization in the nontrivial character, products, translations and the triangle on all boundaries |
| [lower12.py](lower12.py) | Both signs, all spins and lower primary factors, including the two restored currents |
| [bridge.py](bridge.py) | The restored-current equation, its uniform independence in $h$ and the noncommuting scalar test |
| [restored.py](restored.py) | Neutrality under both continuous flavour rotations and the products in the complementary space |
| [singlet12.py](singlet12.py) | Both invariant identities, the traceful anomaly, the extra pairing at pure cubes, and uniform corrected ranks |
| [primary.py](primary.py) | Signed multiplicities from independent colour permutations, including the enhanced continuous weights |
| [checks12.py](checks12.py) | All 504 five-letter triangle columns against the [matrix Jacobian](../massey/konishi.py), pure ghost spin projections, the full trace-identity span and direct matrices without the order-nine decomposition |

For the final test, before imposing identities the preceding, source and output dimensions are $136,270,94$. The incoming rank is 117 and adding all translations gives 136. The full outgoing rank is 91 at a smooth cubic and 89 at a restored cubic. At four colours stack the ten relations with the outgoing map. The rank is 93 in either case. Thus
$$
 270-117-(93-10)=70,\qquad (94-10)-(93-10)=1 .
$$
The second number counts the remaining bosonic partner space at different energy and charge. The unreduced checks use $h=0,-2,1,2$ and pure cubes, with a second colour parameter for three of them. The all-parameter proof uses the orbit calculation and polynomial pivots.
