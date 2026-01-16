Title: High-Order Symmetric Positive Interior Quadrature Rules on Two and Three Dimensional Domains
Authors: Moustapha Diallo and Zelalem Arega Worku
Contact: <mdiallo@uwaterloo.ca>

# Quadrature Rule File Formats

Quadrature rules are provided in two formats: **compact** and **expanded**, each available in `Float64` and `BigFloat` precision.

Let the domain have symmetries `S_i` for `i = 1, ..., m`, and let `s_i` be the number of orbits in symmetry `S_i`.

## Compact Format

The compact file is structured as:

Line 1:
[s1, s2, ..., sm]

Lines 2 to 1 + s1:
<parameters> <weight>

Lines 2 + s1 to 1 + s1 + s2:
<parameters> <weight>

and so on for each symmetry.

Each line contains the parameters of one orbit followed by its weight.

## Expanded Format

The expanded format lists all quadrature nodes explicitly.

In 3D:

Line 1:
x-coordinate, y-coordinate, z-coordinate, weight

Lines > 1:
<x-coordinate>, <y-coordinate>, <z-coordinate>, <weight>

In 2D, the format is identical except the z-coordinate column is omitted.

## Precision

| Representation | Float64  | BigFloat    |
| -------------- | -------- | ----------- |
| Compact        | compact  | compact_hp  |
| Expanded       | expanded | expanded_hp |

## Accuracy

For a quadrature rule of degree q, the absolute error in any monomial integral of degree <= q is:

- less than 1e-13 for Float64 files
- less than 1e-66 for BigFloat files

These bounds apply to both compact and expanded formats.
