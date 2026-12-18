using DoubleDouble;
using DoubleDoubleComplex;

namespace ComplexAlgebra {
    public partial class ComplexMatrixHP {
        public static (ComplexMatrixHP q, ComplexMatrixHP r) QR(ComplexMatrixHP m) {
            if (!IsSquare(m)) {
                throw new ArgumentException("not square matrix", nameof(m));
            }

            int n = m.Size;
            if (!IsFinite(m)) {
                return (Invalid(n), Invalid(n));
            }
            if (IsZero(m)) {
                return (Identity(n), Zero(n));
            }

            int exponent = m.MaxExponent;
            ComplexMatrixHP r = ScaleB(m, -exponent), q = Identity(n);
            ComplexHP[] u = new ComplexHP[n];

            for (int k = 0; k < n - 1; k++) {
                int column_exponent = int.MinValue;
                for (int i = k; i < n; i++) {
                    column_exponent = int.Max(column_exponent, ComplexHP.ILogB(r.e[i, k]));
                }
                if (column_exponent == int.MinValue) {
                    continue;
                }

                qdouble square_norm = qdouble.Zero;
                for (int i = k; i < n; i++) {
                    u[i] = ComplexHP.Ldexp(r.e[i, k], -column_exponent);
                    square_norm += u[i].SquareNorm;
                }

                qdouble norm = qdouble.Sqrt(square_norm);
                ComplexHP phase = ComplexHP.IsZero(u[k]) ? ComplexHP.One : u[k].Normal;
                u[k] += phase * norm;
                square_norm = qdouble.Zero;
                for (int i = k; i < n; i++) {
                    square_norm += u[i].SquareNorm;
                }
                qdouble factor = 2 / square_norm;

                // Apply the reflector from the left to R and from the right to Q.
                for (int j = k; j < n; j++) {
                    ComplexHP dot = ComplexHP.Zero;
                    for (int i = k; i < n; i++) {
                        dot += u[i].Conj * r.e[i, j];
                    }
                    dot *= factor;
                    for (int i = k; i < n; i++) {
                        r.e[i, j] -= u[i] * dot;
                    }
                }

                for (int i = 0; i < n; i++) {
                    ComplexHP dot = ComplexHP.Zero;
                    for (int j = k; j < n; j++) {
                        dot += q.e[i, j] * u[j];
                    }
                    dot *= factor;
                    for (int j = k; j < n; j++) {
                        q.e[i, j] -= dot * u[j].Conj;
                    }
                }

                for (int i = k + 1; i < n; i++) {
                    r.e[i, k] = ComplexHP.Zero;
                }
            }

            for (int i = 0; i < n; i++) {
                if (qdouble.IsNegative(r.e[i, i].R)) {
                    q[.., i] = -q[.., i];
                    r[i, ..] = -r[i, ..];
                }
            }

            return (q, ScaleB(r, exponent));
        }
    }
}
