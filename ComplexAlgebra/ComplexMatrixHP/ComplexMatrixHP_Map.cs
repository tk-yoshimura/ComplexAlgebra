using DoubleDoubleComplex;

namespace ComplexAlgebra {
    public partial class ComplexMatrixHP {
        public static implicit operator ComplexMatrixHP((Func<ComplexHP, ComplexHP> func, ComplexMatrixHP arg) sel) {
            return Func(sel.func, sel.arg);
        }

        public static implicit operator ComplexMatrixHP((Func<ComplexHP, ComplexHP, ComplexHP> func, (ComplexMatrixHP matrix1, ComplexMatrixHP matrix2) args) sel) {
            return Func(sel.func, sel.args.matrix1, sel.args.matrix2);
        }

        public static implicit operator ComplexMatrixHP((Func<ComplexHP, ComplexHP, ComplexHP, ComplexHP> func, (ComplexMatrixHP matrix1, ComplexMatrixHP matrix2, ComplexMatrixHP matrix3) args) sel) {
            return Func(sel.func, sel.args.matrix1, sel.args.matrix2, sel.args.matrix3);
        }

        public static implicit operator ComplexMatrixHP((Func<ComplexHP, ComplexHP, ComplexHP, ComplexHP, ComplexHP> func, (ComplexMatrixHP matrix1, ComplexMatrixHP matrix2, ComplexMatrixHP matrix3, ComplexMatrixHP matrix4) args) sel) {
            return Func(sel.func, sel.args.matrix1, sel.args.matrix2, sel.args.matrix3, sel.args.matrix4);
        }

        public static implicit operator ComplexMatrixHP((Func<ComplexHP, ComplexHP, ComplexHP> func, ComplexVectorHP vector_row, ComplexVectorHP vector_column) sel) {
            return Map(sel.func, sel.vector_row, sel.vector_column);
        }

        public static ComplexMatrixHP Func(Func<ComplexHP, ComplexHP> f, ComplexMatrixHP matrix) {
            ComplexHP[,] x = matrix.e, v = new ComplexHP[matrix.Rows, matrix.Columns];

            for (int i = 0; i < v.GetLength(0); i++) {
                for (int j = 0; j < v.GetLength(1); j++) {
                    v[i, j] = f(x[i, j]);
                }
            }

            return new ComplexMatrixHP(v, cloning: false);
        }

        public static ComplexMatrixHP Func(Func<ComplexHP, ComplexHP, ComplexHP> f, ComplexMatrixHP matrix1, ComplexMatrixHP matrix2) {
            if (matrix1.Shape != matrix2.Shape) {
                throw new ArgumentException("mismatch size", $"{nameof(matrix1)},{nameof(matrix2)}");
            }

            ComplexHP[,] x = matrix1.e, y = matrix2.e, v = new ComplexHP[matrix1.Rows, matrix1.Columns];

            for (int i = 0; i < v.GetLength(0); i++) {
                for (int j = 0; j < v.GetLength(1); j++) {
                    v[i, j] = f(x[i, j], y[i, j]);
                }
            }

            return new ComplexMatrixHP(v, cloning: false);
        }

        public static ComplexMatrixHP Func(Func<ComplexHP, ComplexHP, ComplexHP, ComplexHP> f, ComplexMatrixHP matrix1, ComplexMatrixHP matrix2, ComplexMatrixHP matrix3) {
            if (matrix1.Shape != matrix2.Shape || matrix1.Shape != matrix3.Shape) {
                throw new ArgumentException("mismatch size", $"{nameof(matrix1)},{nameof(matrix2)},{nameof(matrix3)}");
            }

            ComplexHP[,] x = matrix1.e, y = matrix2.e, z = matrix3.e, v = new ComplexHP[matrix1.Rows, matrix1.Columns];

            for (int i = 0; i < v.GetLength(0); i++) {
                for (int j = 0; j < v.GetLength(1); j++) {
                    v[i, j] = f(x[i, j], y[i, j], z[i, j]);
                }
            }

            return new ComplexMatrixHP(v, cloning: false);
        }

        public static ComplexMatrixHP Func(Func<ComplexHP, ComplexHP, ComplexHP, ComplexHP, ComplexHP> f, ComplexMatrixHP matrix1, ComplexMatrixHP matrix2, ComplexMatrixHP matrix3, ComplexMatrixHP matrix4) {
            if (matrix1.Shape != matrix2.Shape || matrix1.Shape != matrix3.Shape || matrix1.Shape != matrix4.Shape) {
                throw new ArgumentException("mismatch size", $"{nameof(matrix1)},{nameof(matrix2)},{nameof(matrix3)},{nameof(matrix4)}");
            }

            ComplexHP[,] x = matrix1.e, y = matrix2.e, z = matrix3.e, w = matrix4.e, v = new ComplexHP[matrix1.Rows, matrix1.Columns];

            for (int i = 0; i < v.GetLength(0); i++) {
                for (int j = 0; j < v.GetLength(1); j++) {
                    v[i, j] = f(x[i, j], y[i, j], z[i, j], w[i, j]);
                }
            }

            return new ComplexMatrixHP(v, cloning: false);
        }

        public static ComplexMatrixHP Map(Func<ComplexHP, ComplexHP, ComplexHP> f, ComplexVectorHP vector_row, ComplexVectorHP vector_column) {
            ComplexHP[] row = vector_row.v, col = vector_column.v;
            ComplexHP[,] v = new ComplexHP[row.Length, col.Length];

            for (int i = 0; i < v.GetLength(0); i++) {
                for (int j = 0; j < v.GetLength(1); j++) {
                    v[i, j] = f(row[i], col[j]);
                }
            }

            return new ComplexMatrixHP(v, cloning: false);
        }
    }
}
