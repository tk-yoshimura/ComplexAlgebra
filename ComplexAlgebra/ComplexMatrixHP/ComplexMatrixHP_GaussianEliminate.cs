using DoubleDouble;
using DoubleDoubleComplex;
using System.Diagnostics;

namespace ComplexAlgebra {
    public partial class ComplexMatrixHP {
        private static ComplexMatrixHP Invert2x2(ComplexMatrixHP m) {
            Debug.Assert(m.Shape == (2, 2));

            int exponent = m.MaxExponent;
            m = ScaleB(m, -exponent);

            ComplexHP det = Det2x2(m);

            return DivideAdjugate(
                new ComplexHP[,] {
                    { m.e[1, 1], -m.e[0, 1] },
                    { -m.e[1, 0], m.e[0, 0] }
                }, det, exponent);
        }

        private static ComplexMatrixHP Invert3x3(ComplexMatrixHP m) {
            Debug.Assert(m.Shape == (3, 3));

            int exponent = m.MaxExponent;
            m = ScaleB(m, -exponent);

            ComplexHP det = Det3x3(m);
            return DivideAdjugate(
                new ComplexHP[,] {
                    { m.e[1, 1] * m.e[2, 2] - m.e[1, 2] * m.e[2, 1],
                      m.e[0, 2] * m.e[2, 1] - m.e[0, 1] * m.e[2, 2],
                      m.e[0, 1] * m.e[1, 2] - m.e[0, 2] * m.e[1, 1] },
                    { m.e[1, 2] * m.e[2, 0] - m.e[1, 0] * m.e[2, 2],
                      m.e[0, 0] * m.e[2, 2] - m.e[0, 2] * m.e[2, 0],
                      m.e[0, 2] * m.e[1, 0] - m.e[0, 0] * m.e[1, 2] },
                    { m.e[1, 0] * m.e[2, 1] - m.e[1, 1] * m.e[2, 0],
                      m.e[0, 1] * m.e[2, 0] - m.e[0, 0] * m.e[2, 1],
                      m.e[0, 0] * m.e[1, 1] - m.e[0, 1] * m.e[1, 0] }
                }, det, exponent);
        }

        private static ComplexMatrixHP DivideAdjugate(ComplexHP[,] adjugate, ComplexHP det, int matrix_exponent) {
            int size = adjugate.GetLength(0);
            if (ComplexHP.IsZero(det)) {
                return Invalid(size);
            }

            int det_exponent = ComplexHP.ILogB(det);
            ComplexHP det_mantissa = ComplexHP.Ldexp(det, -det_exponent);
            for (int i = 0; i < size; i++) {
                for (int j = 0; j < size; j++) {
                    ComplexHP value = adjugate[i, j];
                    if (!ComplexHP.IsZero(value)) {
                        int value_exponent = ComplexHP.ILogB(value);
                        ComplexHP quotient = ComplexHP.Ldexp(value, -value_exponent) / det_mantissa;
                        adjugate[i, j] = ComplexHP.Ldexp(quotient, value_exponent - det_exponent - matrix_exponent);
                    }
                }
            }

            return new ComplexMatrixHP(adjugate, cloning: false);
        }

        private static ComplexMatrixHP GaussianEliminate(ComplexMatrixHP m) {
            if (!IsSquare(m)) {
                throw new ArgumentException("not square matrix", nameof(m));
            }

            int n = m.Size;

            if (!IsFinite(m)) {
                return Invalid(n, n);
            }

            int exponent = m.MaxExponent;
            ComplexMatrixHP v = Identity(m.Rows), u = ScaleB(m, -exponent);

            for (int i = 0; i < n; i++) {
                qdouble pivot_abs = u.e[i, i].SquareNorm;
                int p = i;

                for (int j = i + 1; j < n; j++) {
                    if (u.e[j, i].SquareNorm > pivot_abs) {
                        pivot_abs = u.e[j, i].SquareNorm;
                        p = j;
                    }
                }

                if (qdouble.ILogB(pivot_abs) <= singular_pivot_square_exponent) {
                    return Invalid(v.Rows, v.Columns);
                }

                if (p != i) {
                    for (int j = 0; j < n; j++) {
                        (u.e[p, j], u.e[i, j]) = (u.e[i, j], u.e[p, j]);
                    }

                    for (int j = 0; j < n; j++) {
                        (v.e[p, j], v.e[i, j]) = (v.e[i, j], v.e[p, j]);
                    }
                }

                ComplexHP inv_mii = 1 / u.e[i, i];
                u.e[i, i] = ComplexHP.One;
                for (int j = i + 1; j < n; j++) {
                    u.e[i, j] *= inv_mii;
                }
                for (int j = 0; j < n; j++) {
                    v.e[i, j] *= inv_mii;
                }

                for (int j = i + 1; j < n; j++) {
                    ComplexHP mul = u.e[j, i];
                    u.e[j, i] = ComplexHP.Zero;
                    for (int k = i + 1; k < n; k++) {
                        u.e[j, k] -= u.e[i, k] * mul;
                    }
                    for (int k = 0; k < n; k++) {
                        v.e[j, k] -= v.e[i, k] * mul;
                    }
                }
            }

            for (int i = n - 1; i >= 0; i--) {
                for (int j = i - 1; j >= 0; j--) {
                    ComplexHP mul = u.e[j, i];
                    for (int k = i; k < n; k++) {
                        u.e[j, k] = ComplexHP.Zero;
                    }
                    for (int k = 0; k < n; k++) {
                        v.e[j, k] -= v.e[i, k] * mul;
                    }
                }
            }

            v = ScaleB(v, -exponent);

            return v;
        }

        public static ComplexVectorHP Solve(ComplexMatrixHP m, ComplexVectorHP v) {
            if (!IsSquare(m) || m.Size != v.Dim) {
                throw new ArgumentException("invalid size", $"{nameof(m)}, {nameof(v)}");
            }

            int n = m.Size;

            if (!IsFinite(m)) {
                return ComplexVectorHP.Invalid(n);
            }

            int exponent = m.MaxExponent;
            ComplexMatrixHP u = ScaleB(m, -exponent);
            v = v.Copy();

            for (int i = 0; i < n; i++) {
                qdouble pivot_abs = u.e[i, i].SquareNorm;
                int p = i;

                for (int j = i + 1; j < n; j++) {
                    if (u.e[j, i].SquareNorm > pivot_abs) {
                        pivot_abs = u.e[j, i].SquareNorm;
                        p = j;
                    }
                }

                if (qdouble.ILogB(pivot_abs) <= singular_pivot_square_exponent) {
                    return ComplexVectorHP.Invalid(v.Dim);
                }

                if (p != i) {
                    for (int j = 0; j < n; j++) {
                        (u.e[p, j], u.e[i, j]) = (u.e[i, j], u.e[p, j]);
                    }

                    (v[p], v[i]) = (v[i], v[p]);
                }

                ComplexHP inv_mii = 1 / u.e[i, i];
                u.e[i, i] = ComplexHP.One;
                for (int j = i + 1; j < n; j++) {
                    u.e[i, j] *= inv_mii;
                }
                v[i] *= inv_mii;

                for (int j = i + 1; j < n; j++) {
                    ComplexHP mul = u.e[j, i];
                    u.e[j, i] = ComplexHP.Zero;
                    for (int k = i + 1; k < n; k++) {
                        u.e[j, k] -= u.e[i, k] * mul;
                    }
                    v[j] -= v[i] * mul;
                }
            }

            for (int i = n - 1; i >= 0; i--) {
                for (int j = i - 1; j >= 0; j--) {
                    ComplexHP mul = u.e[j, i];
                    for (int k = i; k < n; k++) {
                        u.e[j, k] = ComplexHP.Zero;
                    }
                    v[j] -= v[i] * mul;
                }
            }

            v = ComplexVectorHP.ScaleB(v, -exponent);

            return v;
        }
    }
}
