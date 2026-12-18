using DoubleDouble;
using DoubleDoubleComplex;
using System.Diagnostics;

namespace ComplexAlgebra {
    public partial class ComplexMatrixHP {
        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        private const int svd_tolerance_exponent = -200;

        public static (ComplexMatrixHP u, ComplexVectorHP s, ComplexMatrixHP v) SVD(ComplexMatrixHP m) {
            if (m.Rows < 1 || m.Columns < 1) {
                throw new ArgumentException("empty matrix", nameof(m));
            }
            if (m.Rows < m.Columns) {
                (ComplexMatrixHP vh, ComplexVectorHP sh, ComplexMatrixHP uh) = SVD(m.H);
                return (uh, sh, vh);
            }

            int rows = m.Rows, columns = m.Columns;
            if (!IsFinite(m)) {
                return (Invalid(rows), ComplexVectorHP.Invalid(columns), Invalid(columns));
            }
            if (IsZero(m)) {
                return (Identity(rows), ComplexVectorHP.Zero(columns), Identity(columns));
            }

            int exponent = m.MaxExponent;
            ComplexVectorHP[] left = ScaleB(m, -exponent).Verticals;
            ComplexVectorHP[] right = Identity(columns).Verticals;
            qdouble[] squares = Array.ConvertAll(left, column => column.SquareNorm);
            qdouble[] norms = Array.ConvertAll(squares, qdouble.Sqrt);

            // One-sided Jacobi rotations orthogonalize the columns and accumulate the right singular vectors.
            for (long sweep = 0; sweep < 8L * columns; sweep++) {
                bool converged = true;
                for (int i = 0; i < columns - 1; i++) {
                    for (int j = i + 1; j < columns; j++) {
                        ComplexHP product = ComplexVectorHP.Dot(left[j], left[i]);
                        qdouble magnitude = product.Norm;
                        if (magnitude <= qdouble.Ldexp(norms[i], svd_tolerance_exponent) * norms[j]) {
                            continue;
                        }

                        qdouble difference = qdouble.Ldexp(squares[j] - squares[i], -1);
                        qdouble t = magnitude / (qdouble.Abs(difference) + qdouble.Hypot(difference, magnitude));
                        if (difference < 0d) {
                            t = -t;
                        }

                        qdouble cosine = 1d / qdouble.Hypot(qdouble.One, t);
                        ComplexHP sine = (product / magnitude) * (t * cosine);
                        RotateSvdColumns(left[i], left[j], cosine, sine);
                        RotateSvdColumns(right[i], right[j], cosine, sine);

                        squares[i] = left[i].SquareNorm;
                        squares[j] = left[j].SquareNorm;
                        norms[i] = qdouble.Sqrt(squares[i]);
                        norms[j] = qdouble.Sqrt(squares[j]);
                        converged = false;
                    }
                }
                if (converged) {
                    break;
                }
            }

            int[] order = [.. Enumerable.Range(0, columns).OrderByDescending(i => norms[i])];
            ComplexVectorHP singular_values = ComplexVectorHP.Zero(columns);
            ComplexVectorHP[] basis = new ComplexVectorHP[rows], sorted_right = new ComplexVectorHP[columns];
            qdouble rank_threshold = qdouble.Ldexp(norms[order[0]], svd_tolerance_exponent);
            int rank = 0;
            for (int i = 0; i < columns; i++) {
                int index = order[i];
                sorted_right[i] = right[index];
                qdouble sigma = norms[index];
                if (sigma > rank_threshold) {
                    singular_values[i] = qdouble.Ldexp(sigma, exponent);
                    basis[rank++] = left[index] / sigma;
                }
            }

            for (int i = rank; i < rows; i++) {
                int axis = Enumerable.Range(0, rows).MinBy(k => {
                    qdouble projection = qdouble.Zero;
                    for (int j = 0; j < i; j++) {
                        projection += basis[j][k].SquareNorm;
                    }
                    return projection;
                });

                ComplexVectorHP column = ComplexVectorHP.Zero(rows);
                column[axis] = ComplexHP.One;
                for (int j = 0; j < i; j++) {
                    ComplexVectorHP previous = basis[j];
                    column -= (ComplexVectorHP.Dot(column, previous) / previous.SquareNorm) * previous;
                }
                basis[i] = column.Normal;
            }

            return (HConcat(basis), singular_values, HConcat(sorted_right));
        }

        private static void RotateSvdColumns(ComplexVectorHP a, ComplexVectorHP b, qdouble cosine, ComplexHP sine) {
            ComplexHP conjugate = sine.Conj;
            for (int i = 0; i < a.Dim; i++) {
                ComplexHP x = a[i], y = b[i];
                a[i] = cosine * x - conjugate * y;
                b[i] = sine * x + cosine * y;
            }
        }
    }
}
