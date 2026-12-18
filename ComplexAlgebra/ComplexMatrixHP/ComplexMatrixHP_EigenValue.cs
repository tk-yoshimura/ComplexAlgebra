using DoubleDouble;
using DoubleDoubleComplex;
using System.Diagnostics;

namespace ComplexAlgebra {
    public partial class ComplexMatrixHP {
        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        private const int eigen_deflation_exponent = -203;

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        private const int eigen_residual_exponent = -196;

        public static ComplexHP[] EigenValues(ComplexMatrixHP m, int precision_level = -1) =>
            Eigenpairs(m, precision_level, compute_vectors: false).eigen_values;

        public static (ComplexHP[] eigen_values, ComplexVectorHP[] eigen_vectors) EigenValueVectors(
            ComplexMatrixHP m, int precision_level = -1) =>
            Eigenpairs(m, precision_level, compute_vectors: true);

        private static (ComplexHP[] eigen_values, ComplexVectorHP[] eigen_vectors) Eigenpairs(
            ComplexMatrixHP m, int precision_level, bool compute_vectors) {
            if (!IsSquare(m) || m.Size < 1) {
                throw new ArgumentException("not square matrix", nameof(m));
            }

            int size = m.Size;
            ComplexHP[] values;
            ComplexVectorHP[] vectors = [];

            if (!IsFinite(m)) {
                values = ComplexVectorHP.Invalid(size);
                if (compute_vectors) {
                    vectors = [.. Enumerable.Range(0, size).Select(_ => ComplexVectorHP.Invalid(size))];
                }
            }
            else if (IsDiagonal(m)) {
                values = m.Diagonals;
                if (compute_vectors) {
                    vectors = Identity(size).Verticals;
                }
            }
            else {
                int exponent = size == 2 && m[0, 0] == m[1, 1] ? 0 : m.MaxExponent;
                ComplexMatrixHP scaled = ScaleB(m, -exponent);
                if (size == 2) {
                    var (first, second, offset, correction) = Eigenvalues2x2(scaled);
                    values = [first, second];
                    if (compute_vectors) {
                        vectors = [
                            Eigenvector2x2(scaled, correction, offset),
                            Eigenvector2x2(scaled, -offset, -correction)
                        ];
                    }
                }
                else {
                    long iterations = precision_level >= 0 ? precision_level : 32L * size;
                    values = IterateEigenvalues(scaled, iterations);
                    if (compute_vectors) {
                        vectors = Array.ConvertAll(values, value => InverseIteration(scaled, value, iterations));
                    }
                }

                values = Array.ConvertAll(values, value => ComplexHP.Ldexp(value, exponent));
            }

            int[] order = [.. Enumerable.Range(0, size).OrderByDescending(i => values[i].Norm)];
            return (Array.ConvertAll(order, i => values[i]),
                compute_vectors ? Array.ConvertAll(order, i => vectors[i]) : []);
        }

        private static ComplexHP[] IterateEigenvalues(ComplexMatrixHP matrix, long iteration_limit) {
            ComplexHP[] values = new ComplexHP[matrix.Size];
            ComplexMatrixHP active = matrix;
            long iterations = 0;
            int steps_since_deflation = 0;

            while (active.Size > 2) {
                int last = active.Size - 1;
                ComplexVectorHP lower = active[last, ..last];
                if (lower.MaxExponent < eigen_deflation_exponent) {
                    values[last] = active[last, last];
                    active = active[..last, ..last];
                    steps_since_deflation = 0;
                    continue;
                }
                if (iterations >= iteration_limit) {
                    active.Diagonals.CopyTo(values, 0);
                    return values;
                }

                ComplexHP shift = Eigenvalues2x2(active[^2.., ^2..]).second;
                if (++steps_since_deflation % 16 == 0) {
                    // Break cycles when the trailing 2-by-2 block gives a stationary shift.
                    shift = active[last, last] + lower.Norm;
                }

                (ComplexMatrixHP q, ComplexMatrixHP r) = QR(DiagonalAdd(active, -shift));
                active = DiagonalAdd(r * q, shift);
                iterations++;
            }

            (values[0], values[1], _, _) = Eigenvalues2x2(active);
            return values;
        }

        private static (ComplexHP first, ComplexHP second, ComplexHP offset, ComplexHP correction)
            Eigenvalues2x2(ComplexMatrixHP m) {
            ComplexHP a = m[0, 0], b = m[0, 1], c = m[1, 0], d = m[1, 1];
            if (ComplexHP.IsZero(b) || ComplexHP.IsZero(c)) {
                return (a, d, a - d, ComplexHP.Zero);
            }

            if (a == d) {
                int b_exponent = ComplexHP.ILogB(b);
                int root_exponent = (b_exponent + ComplexHP.ILogB(c)) >> 1;
                ComplexHP radicand = ComplexHP.Ldexp(b, -b_exponent) * ComplexHP.Ldexp(c, b_exponent - 2 * root_exponent);
                ComplexHP coupling = ComplexHP.Ldexp(ComplexHP.Sqrt(radicand), root_exponent);
                return (a + coupling, d - coupling, coupling, coupling);
            }

            ComplexHP half_difference = ComplexHP.Ldexp(a - d, -1);
            ComplexHP product = b * c;
            ComplexHP root = ComplexHP.Sqrt(half_difference * half_difference + product);
            ComplexHP offset = half_difference + root, alternative = half_difference - root;
            if (alternative.SquareNorm > offset.SquareNorm) {
                offset = alternative;
            }

            // Recover the smaller offset from the product to avoid subtracting nearly equal values.
            ComplexHP correction = ComplexHP.IsZero(offset) ? ComplexHP.Zero : product / offset;
            return (a + correction, d - correction, offset, correction);
        }

        private static ComplexVectorHP Eigenvector2x2(ComplexMatrixHP m, ComplexHP from_a, ComplexHP from_d) {
            ComplexHP b = m[0, 1], c = m[1, 0];
            int upper = int.Max(ComplexHP.ILogB(b), ComplexHP.ILogB(from_a));
            int lower = int.Max(ComplexHP.ILogB(c), ComplexHP.ILogB(from_d));
            ComplexVectorHP vector = upper >= lower ? new(b, from_a) : new(from_d, c);
            return vector.Normal;
        }

        private static ComplexVectorHP InverseIteration(ComplexMatrixHP matrix, ComplexHP value, long limit) {
            // Offset the approximate eigenvalue before factoring to keep small pivots above the singularity threshold.
            ComplexHP shift = -value + qdouble.Ldexp(qdouble.One, -150);
            ComplexMatrixHP inverse = DiagonalAdd(matrix, shift).Inverse;
            if (!IsFinite(inverse)) {
                return ComplexVectorHP.Invalid(matrix.Size);
            }

            ComplexVectorHP vector = inverse.Verticals.MaxBy(column => column.Norm).Normal;
            qdouble residual = (matrix * vector - value * vector).Norm;
            for (long i = 0; i < limit && !qdouble.IsZero(residual); i++) {
                ComplexVectorHP next = (inverse * vector).Normal;
                qdouble next_residual = (matrix * next - value * next).Norm;
                if (!qdouble.IsFinite(next_residual)
                    || (qdouble.ILogB(residual) < eigen_residual_exponent && next_residual >= residual)) {
                    break;
                }
                vector = next;
                residual = next_residual;
            }

            return vector;
        }
    }
}
