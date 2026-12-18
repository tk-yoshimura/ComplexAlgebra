using Algebra;
using DoubleDouble;
using DoubleDoubleComplex;
using System.Diagnostics;

namespace ComplexAlgebra {
    public partial class ComplexMatrixHP {
        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        private const int singular_pivot_square_exponent = -400;

        private static (int[] pivot, int pivot_det, ComplexMatrixHP l, ComplexMatrixHP u) LUKernel(ComplexMatrixHP m) {
            if (!IsSquare(m)) {
                throw new ArgumentException("not square matrix", nameof(m));
            }

            int n = m.Size;

            int[] ps = (new int[n]).Select((_, idx) => idx).ToArray();
            int pivot_det = 1;

            if (!IsFinite(m)) {
                return (ps, 1, Invalid(n), Invalid(n));
            }
            if (IsZero(m)) {
                return (ps, 1, Invalid(n), Zero(n));
            }

            int exponent = m.MaxExponent;
            m = ScaleB(m, -exponent);

            ComplexMatrixHP l = Zero(n), u = Zero(n);

            for (int i = 0; i < n; i++) {
                qdouble pivot_abs = m.e[i, i].SquareNorm;
                int r = i;

                for (int j = i + 1; j < n; j++) {
                    if (m.e[j, i].SquareNorm > pivot_abs) {
                        pivot_abs = m.e[j, i].SquareNorm;
                        r = j;
                    }
                }

                if (qdouble.ILogB(pivot_abs) <= singular_pivot_square_exponent) {
                    return (ps, 0, Invalid(n), Zero(n));
                }

                if (r != i) {
                    for (int j = 0; j < n; j++) {
                        (m.e[r, j], m.e[i, j]) = (m.e[i, j], m.e[r, j]);
                    }

                    (ps[r], ps[i]) = (ps[i], ps[r]);

                    pivot_det = -pivot_det;
                }

                for (int j = i + 1; j < n; j++) {
                    ComplexHP mul = m.e[j, i] / m.e[i, i];
                    m.e[j, i] = mul;

                    for (int k = i + 1; k < n; k++) {
                        m.e[j, k] -= m.e[i, k] * mul;
                    }
                }
            }

            for (int i = 0; i < n; i++) {
                l.e[i, i] = ComplexHP.One;

                int j = 0;
                for (; j < i; j++) {
                    l.e[i, j] = m.e[i, j];
                }
                for (; j < n; j++) {
                    u.e[i, j] = m.e[i, j];
                }
            }

            u = ScaleB(u, exponent);

            return (ps, pivot_det, l, u);
        }

        public static (MatrixHP p, ComplexMatrixHP l, ComplexMatrixHP u) LU(ComplexMatrixHP m) {
            (int[] ps, int pivot_det, ComplexMatrixHP l, ComplexMatrixHP u) = LUKernel(m);

            int n = m.Size;

            if (pivot_det == 0) {
                return (MatrixHP.Identity(n), l, u);
            }

            MatrixHP p = MatrixHP.Zero(n, n);

            for (int i = 0; i < n; i++) {
                p[i, ps[i]] = qdouble.One;
            }

            return (p, l, u);
        }
    }
}
