using DoubleDouble;
using DoubleDoubleComplex;

namespace ComplexAlgebra {
    public partial class ComplexMatrixHP {
        public static ComplexMatrixHP operator +(ComplexMatrixHP matrix) {
            return matrix.Copy();
        }

        public static ComplexMatrixHP operator -(ComplexMatrixHP matrix) {
            ComplexHP[,] ret = new ComplexHP[matrix.Rows, matrix.Columns], e = matrix.e;

            for (int i = 0; i < ret.GetLength(0); i++) {
                for (int j = 0; j < ret.GetLength(1); j++) {
                    ret[i, j] = -e[i, j];
                }
            }

            return new ComplexMatrixHP(ret, cloning: false);
        }

        public static ComplexMatrixHP operator +(ComplexMatrixHP matrix1, ComplexMatrixHP matrix2) {
            if (matrix1.Shape != matrix2.Shape) {
                throw new ArgumentException("mismatch size", $"{nameof(matrix1)},{nameof(matrix2)}");
            }

            ComplexHP[,] ret = new ComplexHP[matrix1.Rows, matrix1.Columns], e1 = matrix1.e, e2 = matrix2.e;

            for (int i = 0; i < ret.GetLength(0); i++) {
                for (int j = 0; j < ret.GetLength(1); j++) {
                    ret[i, j] = e1[i, j] + e2[i, j];
                }
            }

            return new ComplexMatrixHP(ret, cloning: false);
        }

        public static ComplexMatrixHP operator -(ComplexMatrixHP matrix1, ComplexMatrixHP matrix2) {
            if (matrix1.Shape != matrix2.Shape) {
                throw new ArgumentException("mismatch size", $"{nameof(matrix1)},{nameof(matrix2)}");
            }

            ComplexHP[,] ret = new ComplexHP[matrix1.Rows, matrix1.Columns], e1 = matrix1.e, e2 = matrix2.e;

            for (int i = 0; i < ret.GetLength(0); i++) {
                for (int j = 0; j < ret.GetLength(1); j++) {
                    ret[i, j] = e1[i, j] - e2[i, j];
                }
            }

            return new ComplexMatrixHP(ret, cloning: false);
        }

        public static ComplexMatrixHP ElementwiseMul(ComplexMatrixHP matrix1, ComplexMatrixHP matrix2) {
            if (matrix1.Shape != matrix2.Shape) {
                throw new ArgumentException("mismatch size", $"{nameof(matrix1)},{nameof(matrix2)}");
            }

            ComplexHP[,] ret = new ComplexHP[matrix1.Rows, matrix1.Columns], e1 = matrix1.e, e2 = matrix2.e;

            for (int i = 0; i < ret.GetLength(0); i++) {
                for (int j = 0; j < ret.GetLength(1); j++) {
                    ret[i, j] = e1[i, j] * e2[i, j];
                }
            }

            return new ComplexMatrixHP(ret, cloning: false);
        }

        public static ComplexMatrixHP ElementwiseDiv(ComplexMatrixHP matrix1, ComplexMatrixHP matrix2) {
            if (matrix1.Shape != matrix2.Shape) {
                throw new ArgumentException("mismatch size", $"{nameof(matrix1)},{nameof(matrix2)}");
            }

            ComplexHP[,] ret = new ComplexHP[matrix1.Rows, matrix1.Columns], e1 = matrix1.e, e2 = matrix2.e;

            for (int i = 0; i < ret.GetLength(0); i++) {
                for (int j = 0; j < ret.GetLength(1); j++) {
                    ret[i, j] = e1[i, j] / e2[i, j];
                }
            }

            return new ComplexMatrixHP(ret, cloning: false);
        }

        public static ComplexMatrixHP operator *(ComplexMatrixHP matrix1, ComplexMatrixHP matrix2) {
            if (matrix1.Columns != matrix2.Rows) {
                throw new ArgumentException($"mismatch {nameof(matrix1.Columns)} {nameof(matrix2.Rows)}", $"{nameof(matrix1)},{nameof(matrix2)}");
            }

            ComplexHP[,] ret = new ComplexHP[matrix1.Rows, matrix2.Columns], e1 = matrix1.e, e2 = matrix2.T.e;

            for (int i = 0, c = matrix1.Columns; i < ret.GetLength(0); i++) {
                for (int j = 0; j < ret.GetLength(1); j++) {
                    ComplexHP s = ComplexHP.Zero;

                    for (int k = 0; k < c; k++) {
                        s += e1[i, k] * e2[j, k];
                    }

                    ret[i, j] = s;
                }
            }

            return new ComplexMatrixHP(ret, cloning: false);
        }

        public static ComplexVectorHP operator *(ComplexMatrixHP matrix, ComplexVectorHP vector) {
            if (matrix.Columns != vector.Dim) {
                throw new ArgumentException($"mismatch {nameof(matrix.Columns)} {nameof(vector.Dim)}", $"{nameof(matrix)},{nameof(vector)}");
            }

            ComplexHP[] ret = new ComplexHP[matrix.Rows], v = vector.v;
            ComplexHP[,] e = matrix.e;

            for (int i = 0; i < matrix.Rows; i++) {
                ComplexHP s = ComplexHP.Zero;

                for (int j = 0; j < matrix.Columns; j++) {
                    s += e[i, j] * v[j];
                }

                ret[i] = s;
            }

            return new ComplexVectorHP(ret, cloning: false);
        }

        public static ComplexVectorHP operator *(ComplexVectorHP vector, ComplexMatrixHP matrix) {
            if (vector.Dim != matrix.Rows) {
                throw new ArgumentException($"mismatch {nameof(vector.Dim)} {nameof(matrix.Rows)}", $"{nameof(vector)},{nameof(matrix)}");
            }

            ComplexHP[] ret = new ComplexHP[matrix.Columns], v = vector.v;
            ComplexHP[,] e = matrix.T.e;

            for (int j = 0; j < matrix.Columns; j++) {
                ComplexHP s = ComplexHP.Zero;

                for (int i = 0; i < matrix.Rows; i++) {
                    s += v[i] * e[j, i];
                }

                ret[j] = s;
            }

            return new ComplexVectorHP(ret, cloning: false);
        }

        public static ComplexMatrixHP operator +(qdouble r, ComplexMatrixHP matrix) {
            ComplexHP[,] ret = new ComplexHP[matrix.Rows, matrix.Columns], e = matrix.e;

            for (int i = 0; i < ret.GetLength(0); i++) {
                for (int j = 0; j < ret.GetLength(1); j++) {
                    ret[i, j] = r + e[i, j];
                }
            }

            return new ComplexMatrixHP(ret, cloning: false);
        }

        public static ComplexMatrixHP operator +(ComplexHP r, ComplexMatrixHP matrix) {
            ComplexHP[,] ret = new ComplexHP[matrix.Rows, matrix.Columns], e = matrix.e;

            for (int i = 0; i < ret.GetLength(0); i++) {
                for (int j = 0; j < ret.GetLength(1); j++) {
                    ret[i, j] = r + e[i, j];
                }
            }

            return new ComplexMatrixHP(ret, cloning: false);
        }

        public static ComplexMatrixHP operator +(ComplexMatrixHP matrix, qdouble r) {
            return r + matrix;
        }

        public static ComplexMatrixHP operator +(ComplexMatrixHP matrix, ComplexHP r) {
            return r + matrix;
        }

        public static ComplexMatrixHP operator -(qdouble r, ComplexMatrixHP matrix) {
            ComplexHP[,] ret = new ComplexHP[matrix.Rows, matrix.Columns], e = matrix.e;

            for (int i = 0; i < ret.GetLength(0); i++) {
                for (int j = 0; j < ret.GetLength(1); j++) {
                    ret[i, j] = r - e[i, j];
                }
            }

            return new ComplexMatrixHP(ret, cloning: false);
        }

        public static ComplexMatrixHP operator -(ComplexHP r, ComplexMatrixHP matrix) {
            ComplexHP[,] ret = new ComplexHP[matrix.Rows, matrix.Columns], e = matrix.e;

            for (int i = 0; i < ret.GetLength(0); i++) {
                for (int j = 0; j < ret.GetLength(1); j++) {
                    ret[i, j] = r - e[i, j];
                }
            }

            return new ComplexMatrixHP(ret, cloning: false);
        }

        public static ComplexMatrixHP operator -(ComplexMatrixHP matrix, qdouble r) {
            return (-r) + matrix;
        }

        public static ComplexMatrixHP operator -(ComplexMatrixHP matrix, ComplexHP r) {
            return (-r) + matrix;
        }

        public static ComplexMatrixHP operator *(qdouble r, ComplexMatrixHP matrix) {
            ComplexHP[,] ret = new ComplexHP[matrix.Rows, matrix.Columns], e = matrix.e;

            for (int i = 0; i < ret.GetLength(0); i++) {
                for (int j = 0; j < ret.GetLength(1); j++) {
                    ret[i, j] = r * e[i, j];
                }
            }

            return new ComplexMatrixHP(ret, cloning: false);
        }

        public static ComplexMatrixHP operator *(ComplexHP r, ComplexMatrixHP matrix) {
            ComplexHP[,] ret = new ComplexHP[matrix.Rows, matrix.Columns], e = matrix.e;

            for (int i = 0; i < ret.GetLength(0); i++) {
                for (int j = 0; j < ret.GetLength(1); j++) {
                    ret[i, j] = r * e[i, j];
                }
            }

            return new ComplexMatrixHP(ret, cloning: false);
        }

        public static ComplexMatrixHP operator *(ComplexMatrixHP matrix, qdouble r) {
            return r * matrix;
        }

        public static ComplexMatrixHP operator *(ComplexMatrixHP matrix, ComplexHP r) {
            return r * matrix;
        }

        public static ComplexMatrixHP operator /(qdouble r, ComplexMatrixHP matrix) {
            ComplexHP[,] ret = new ComplexHP[matrix.Rows, matrix.Columns], e = matrix.e;

            for (int i = 0; i < ret.GetLength(0); i++) {
                for (int j = 0; j < ret.GetLength(1); j++) {
                    ret[i, j] = r / e[i, j];
                }
            }

            return new ComplexMatrixHP(ret, cloning: false);
        }

        public static ComplexMatrixHP operator /(ComplexHP r, ComplexMatrixHP matrix) {
            ComplexHP[,] ret = new ComplexHP[matrix.Rows, matrix.Columns], e = matrix.e;

            for (int i = 0; i < ret.GetLength(0); i++) {
                for (int j = 0; j < ret.GetLength(1); j++) {
                    ret[i, j] = r / e[i, j];
                }
            }

            return new ComplexMatrixHP(ret, cloning: false);
        }

        public static ComplexMatrixHP operator /(ComplexMatrixHP matrix, qdouble r) {
            return Func(value => value / r, matrix);
        }

        public static ComplexMatrixHP operator /(ComplexMatrixHP matrix, ComplexHP r) {
            return Func(value => value / r, matrix);
        }

        public static ComplexMatrixHP DiagonalAdd(ComplexMatrixHP matrix, ComplexHP c) {
            int n = int.Min(matrix.Rows, matrix.Columns);

            ComplexMatrixHP ret = matrix.Copy();

            for (int i = 0; i < n; i++) {
                ret[i, i] += c;
            }

            return ret;
        }

        public static bool operator ==(ComplexMatrixHP matrix1, ComplexMatrixHP matrix2) {
            if (ReferenceEquals(matrix1, matrix2)) {
                return true;
            }
            if (matrix1 is null || matrix2 is null) {
                return false;
            }

            if (matrix1.Shape != matrix2.Shape) {
                return false;
            }

            for (int i = 0; i < matrix1.Rows; i++) {
                for (int j = 0; j < matrix2.Columns; j++) {
                    if (matrix1.e[i, j] != matrix2.e[i, j]) {
                        return false;
                    }
                }
            }

            return true;
        }

        public static bool operator !=(ComplexMatrixHP matrix1, ComplexMatrixHP matrix2) {
            return !(matrix1 == matrix2);
        }
    }
}
