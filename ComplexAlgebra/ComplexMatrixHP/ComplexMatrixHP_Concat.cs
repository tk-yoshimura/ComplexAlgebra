using Algebra;
using DoubleDouble;
using DoubleDoubleComplex;

namespace ComplexAlgebra {
    public partial class ComplexMatrixHP {
        public static ComplexMatrixHP Concat(object[,] blocks) {
            if (blocks.GetLength(0) < 1 || blocks.GetLength(1) < 1) {
                throw new ArgumentException("empty array", nameof(blocks));
            }

            (int rows, int columns)[,] sizes = new (int, int)[blocks.GetLength(0), blocks.GetLength(1)];

            for (int i = 0; i < blocks.GetLength(0); i++) {
                for (int j = 0; j < blocks.GetLength(1); j++) {
                    object block = blocks[i, j];

                    if (block is ComplexMatrixHP cmatrix) {
                        sizes[i, j] = (cmatrix.Rows, cmatrix.Columns);
                    }
                    else if (block is MatrixHP matrix) {
                        sizes[i, j] = (matrix.Rows, matrix.Columns);
                    }
                    else if (block is ComplexMatrix standard) {
                        sizes[i, j] = standard.Shape;
                    }
                    else if (block is Matrix standard_real) {
                        sizes[i, j] = standard_real.Shape;
                    }
                    else if (block is ComplexVectorHP cvector) {
                        sizes[i, j] = (cvector.Dim, 1);
                    }
                    else if (block is VectorHP vector) {
                        sizes[i, j] = (vector.Dim, 1);
                    }
                    else if (block is ComplexVector standard_vector) {
                        sizes[i, j] = (standard_vector.Dim, 1);
                    }
                    else if (block is Vector standard_real_vector) {
                        sizes[i, j] = (standard_real_vector.Dim, 1);
                    }
                    else if (block is ComplexHP or Complex or System.Numerics.Complex or qdouble or ddouble or double or int or long or float or string) {
                        sizes[i, j] = (1, 1);
                    }
                    else {
                        throw new ArgumentException($"unsupported type '{block?.GetType().Name ?? "null"}'", nameof(blocks));
                    }
                }
            }

            for (int i = 0; i < blocks.GetLength(0); i++) {
                for (int j = 0; j < blocks.GetLength(1); j++) {
                    if (sizes[i, 0].rows != sizes[i, j].rows || sizes[0, j].columns != sizes[i, j].columns) {
                        throw new ArgumentException("invalid size", $"{nameof(blocks)}[{i}, {j}]");
                    }
                }
            }

            (int start, int end)[] row_ranges = new (int, int)[blocks.GetLength(0)], column_ranges = new (int, int)[blocks.GetLength(1)];

            row_ranges[0] = (0, sizes[0, 0].rows);
            column_ranges[0] = (0, sizes[0, 0].columns);

            for (int i = 1; i < blocks.GetLength(0); i++) {
                row_ranges[i] = (row_ranges[i - 1].end, row_ranges[i - 1].end + sizes[i, 0].rows);
            }

            for (int j = 1; j < blocks.GetLength(1); j++) {
                column_ranges[j] = (column_ranges[j - 1].end, column_ranges[j - 1].end + sizes[0, j].columns);
            }

            ComplexMatrixHP m = Zero(row_ranges[^1].end, column_ranges[^1].end);

            for (int i = 0; i < blocks.GetLength(0); i++) {
                Range row_range = new(row_ranges[i].start, row_ranges[i].end);

                for (int j = 0; j < blocks.GetLength(1); j++) {
                    Range column_range = new(column_ranges[j].start, column_ranges[j].end);

                    object block = blocks[i, j];

                    if (block is ComplexMatrixHP cmatrix) {
                        m[row_range, column_range] = cmatrix;
                    }
                    else if (block is MatrixHP matrix) {
                        m[row_range, column_range] = matrix;
                    }
                    else if (block is ComplexMatrix standard) {
                        m[row_range, column_range] = standard;
                    }
                    else if (block is Matrix standard_real) {
                        m[row_range, column_range] = standard_real;
                    }
                    else if (block is ComplexVectorHP cvector) {
                        m[row_range, column_ranges[j].start] = cvector;
                    }
                    else if (block is VectorHP vector) {
                        m[row_range, column_ranges[j].start] = vector;
                    }
                    else if (block is ComplexVector standard_vector) {
                        m[row_range, column_ranges[j].start] = standard_vector;
                    }
                    else if (block is Vector standard_real_vector) {
                        m[row_range, column_ranges[j].start] = standard_real_vector;
                    }
                    else {
                        m[row_ranges[i].start, column_ranges[j].start] = ComplexHPValue.FromBlock(block, nameof(blocks));
                    }
                }
            }

            return m;
        }

        public static ComplexMatrixHP Concat(ComplexMatrixHP[,] blocks) {
            if (blocks.GetLength(0) < 1 || blocks.GetLength(1) < 1) {
                throw new ArgumentException("empty array", nameof(blocks));
            }

            (int rows, int columns)[,] sizes = new (int, int)[blocks.GetLength(0), blocks.GetLength(1)];

            for (int i = 0; i < blocks.GetLength(0); i++) {
                for (int j = 0; j < blocks.GetLength(1); j++) {
                    ComplexMatrixHP matrix = blocks[i, j];

                    sizes[i, j] = (matrix.Rows, matrix.Columns);
                }
            }

            for (int i = 0; i < blocks.GetLength(0); i++) {
                for (int j = 0; j < blocks.GetLength(1); j++) {
                    if (sizes[i, 0].rows != sizes[i, j].rows || sizes[0, j].columns != sizes[i, j].columns) {
                        throw new ArgumentException("invalid size", $"{nameof(blocks)}[{i}, {j}]");
                    }
                }
            }

            (int start, int end)[] row_ranges = new (int, int)[blocks.GetLength(0)], column_ranges = new (int, int)[blocks.GetLength(1)];

            row_ranges[0] = (0, sizes[0, 0].rows);
            column_ranges[0] = (0, sizes[0, 0].columns);

            for (int i = 1; i < blocks.GetLength(0); i++) {
                row_ranges[i] = (row_ranges[i - 1].end, row_ranges[i - 1].end + sizes[i, 0].rows);
            }

            for (int j = 1; j < blocks.GetLength(1); j++) {
                column_ranges[j] = (column_ranges[j - 1].end, column_ranges[j - 1].end + sizes[0, j].columns);
            }

            ComplexMatrixHP m = Zero(row_ranges[^1].end, column_ranges[^1].end);

            for (int i = 0; i < blocks.GetLength(0); i++) {
                Range row_range = new(row_ranges[i].start, row_ranges[i].end);

                for (int j = 0; j < blocks.GetLength(1); j++) {
                    Range column_range = new(column_ranges[j].start, column_ranges[j].end);

                    ComplexMatrixHP matrix = blocks[i, j];

                    m[row_range, column_range] = matrix;
                }
            }

            return m;
        }

        public static ComplexMatrixHP VConcat(params ComplexVectorHP[] vectors) {
            if (vectors.Length < 1) {
                throw new ArgumentException("empty array", nameof(vectors));
            }

            int colomns = vectors[0].Dim;

            if (vectors.Any(v => v.Dim != colomns)) {
                throw new ArgumentException("mismatch size", nameof(vectors));
            }

            ComplexMatrixHP m = new(vectors.Length, colomns);

            for (int i = 0; i < vectors.Length; i++) {
                m[i, ..] = vectors[i];
            }

            return m;
        }

        public static ComplexMatrixHP VConcat(params ComplexMatrixHP[] matrixs) {
            if (matrixs.Length < 1) {
                throw new ArgumentException("empty array", nameof(matrixs));
            }

            int colomns = matrixs[0].Columns;

            if (matrixs.Any(m => m.Columns != colomns)) {
                throw new ArgumentException("mismatch size", nameof(matrixs));
            }

            ComplexMatrixHP m = new(matrixs.Sum(m => m.Rows), colomns);

            int row_index = 0;
            foreach (ComplexMatrixHP matrix in matrixs) {
                m[row_index..(row_index + matrix.Rows), ..] = matrix;
                row_index += matrix.Rows;
            }

            return m;
        }

        public static ComplexMatrixHP HConcat(params ComplexVectorHP[] vectors) {
            if (vectors.Length < 1) {
                throw new ArgumentException("empty array", nameof(vectors));
            }

            int rows = vectors[0].Dim;

            if (vectors.Any(v => v.Dim != rows)) {
                throw new ArgumentException("mismatch size", nameof(vectors));
            }

            ComplexMatrixHP m = new(rows, vectors.Length);

            for (int i = 0; i < vectors.Length; i++) {
                m[.., i] = vectors[i];
            }

            return m;
        }

        public static ComplexMatrixHP HConcat(params ComplexMatrixHP[] matrixs) {
            if (matrixs.Length < 1) {
                throw new ArgumentException("empty array", nameof(matrixs));
            }

            int rows = matrixs[0].Rows;

            if (matrixs.Any(m => m.Rows != rows)) {
                throw new ArgumentException("mismatch size", nameof(matrixs));
            }

            ComplexMatrixHP m = new(rows, matrixs.Sum(m => m.Columns));

            int col_index = 0;
            foreach (ComplexMatrixHP matrix in matrixs) {
                m[.., col_index..(col_index + matrix.Columns)] = matrix;
                col_index += matrix.Columns;
            }

            return m;
        }
    }
}
