using ComplexAlgebra;
using DoubleDouble;
using DoubleDoubleComplex;

namespace ComplexAlgebraTests {
    internal static class MatrixHPTestCases {
        internal static ComplexMatrixHP Rectangular => new ComplexHP[,] {
            { (qdouble.Pi, 2), (-2, qdouble.E), (3, -4) },
            { (4, -1), (5, 3), (qdouble.E, -2) }
        };

        internal static ComplexMatrixHP Pivoted => new ComplexHP[,] {
            { 0,       0,       (3, -2), -2 },
            { 0,       (-1, 3),  2,       1 },
            { (2, 1),  (1, -2), (0, 1),  (-1, 1) },
            { 0,       0,       0,       (1, 2) }
        };

        internal static ComplexMatrixHP Singular {
            get {
                ComplexMatrixHP matrix = Pivoted;
                matrix[1, ..] = matrix[0, ..];
                return matrix;
            }
        }

        internal static ComplexMatrixHP LowerCholeskyFactor => new ComplexHP[,] {
            { qdouble.Pi,     0,        0 },
            { (qdouble.E, 1), 2,        0 },
            { (-1, 2),       (3, -1),  4 }
        };

        internal static ComplexMatrixHP RankOne => new ComplexHP[,] {
            { (1, 2),         (-2, 1) },
            { (qdouble.Pi, 3), (-3, qdouble.Pi) },
            { (5, 6),         (-6, 5) }
        };

        internal static ComplexMatrixHP Dense(int rows, int columns, int seed) {
            Random random = new(seed);
            ComplexHP[,] values = new ComplexHP[rows, columns];
            for (int i = 0; i < rows; i++) {
                for (int j = 0; j < columns; j++) {
                    values[i, j] = HighPrecisionTestCase.NextComplex(random);
                }
            }
            return values;
        }

        internal static ComplexMatrixHP Regular(int size, int seed) {
            ComplexMatrixHP matrix = Dense(size, size, seed);
            for (int i = 0; i < size; i++) {
                matrix[i, i] += 20d * size;
            }
            return matrix;
        }
    }
}
