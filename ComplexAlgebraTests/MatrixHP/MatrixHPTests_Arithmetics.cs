using ComplexAlgebra;
using DoubleDouble;
using DoubleDoubleComplex;
using static ComplexAlgebraTests.HighPrecisionTestCase;

namespace ComplexAlgebraTests {
    public partial class ComplexMatrixHPTests {
        [TestMethod]
        [DataRow(1, 4)]
        [DataRow(2, 3)]
        [DataRow(4, 2)]
        public void ElementwiseArithmeticMatchesEachComplexOperation(int rows, int columns) {
            ComplexMatrixHP a = MatrixHPTestCases.Dense(rows, columns, 101), b = MatrixHPTestCases.Dense(rows, columns, 119);
            ComplexMatrixHP sum = a + b, difference = a - b;
            ComplexMatrixHP product = ComplexMatrixHP.ElementwiseMul(a, b), quotient = ComplexMatrixHP.ElementwiseDiv(a, b);

            foreach ((int i, int j, ComplexHP v) in a) {
                Assert.AreEqual(v + b[i, j], sum[i, j]);
                Assert.AreEqual(v - b[i, j], difference[i, j]);
                Assert.AreEqual(v * b[i, j], product[i, j]);
                Assert.AreEqual(v / b[i, j], quotient[i, j]);
            }
        }

        [TestMethod]
        public void ComplexScalarArithmeticWorksOnBothSides() {
            ComplexMatrixHP matrix = MatrixHPTestCases.Rectangular;
            ComplexHP scalar = (qdouble.Ln2, -qdouble.Pi);
            ComplexMatrixHP sum = matrix + scalar, reverseSum = scalar + matrix;
            ComplexMatrixHP difference = matrix - scalar, reverseDifference = scalar - matrix;
            ComplexMatrixHP product = matrix * scalar, reverseProduct = scalar * matrix;
            ComplexMatrixHP quotient = matrix / scalar, reverseQuotient = scalar / matrix;

            foreach ((int i, int j, ComplexHP v) in matrix) {
                Assert.AreEqual(v + scalar, sum[i, j]);
                Assert.AreEqual(scalar + v, reverseSum[i, j]);
                Assert.AreEqual(v - scalar, difference[i, j]);
                Assert.AreEqual(scalar - v, reverseDifference[i, j]);
                Assert.AreEqual(v * scalar, product[i, j]);
                Assert.AreEqual(scalar * v, reverseProduct[i, j]);
                AssertNear((v / scalar - quotient[i, j]).Norm);
                AssertNear((scalar / v - reverseQuotient[i, j]).Norm);
            }
        }

        [TestMethod]
        public void RealScalarArithmeticWorksOnBothSides() {
            ComplexMatrixHP matrix = MatrixHPTestCases.Rectangular;
            qdouble scalar = qdouble.E;
            ComplexMatrixHP sum = matrix + scalar, reverseSum = scalar + matrix;
            ComplexMatrixHP difference = matrix - scalar, reverseDifference = scalar - matrix;
            ComplexMatrixHP product = matrix * scalar, reverseProduct = scalar * matrix;
            ComplexMatrixHP quotient = matrix / scalar, reverseQuotient = scalar / matrix;

            foreach ((int i, int j, ComplexHP v) in matrix) {
                Assert.AreEqual(v + scalar, sum[i, j]);
                Assert.AreEqual(scalar + v, reverseSum[i, j]);
                Assert.AreEqual(v - scalar, difference[i, j]);
                Assert.AreEqual(scalar - v, reverseDifference[i, j]);
                Assert.AreEqual(v * scalar, product[i, j]);
                Assert.AreEqual(scalar * v, reverseProduct[i, j]);
                AssertNear((v / scalar - quotient[i, j]).Norm);
                AssertNear((scalar / v - reverseQuotient[i, j]).Norm);
            }
        }

        [TestMethod]
        public void UnarySignsAndDiagonalAdditionDoNotChangeTheSource() {
            ComplexMatrixHP matrix = MatrixHPTestCases.Rectangular;
            ComplexHP scalar = (qdouble.E, 4);
            ComplexMatrixHP shifted = ComplexMatrixHP.DiagonalAdd(matrix, scalar);

            Assert.AreEqual(matrix, +matrix);
            Assert.AreEqual(matrix, -(-matrix));
            foreach ((int i, int j, ComplexHP value) in matrix) {
                Assert.AreEqual(i == j ? value + scalar : value, shifted[i, j]);
            }
            Assert.AreEqual(MatrixHPTestCases.Rectangular, matrix);
        }

        [TestMethod]
        public void MatrixProductContractsTheSharedDimension() {
            ComplexMatrixHP a = MatrixHPTestCases.Rectangular, b = MatrixHPTestCases.Dense(3, 4, 451);
            ComplexMatrixHP product = a * b;

            Assert.AreEqual((2, 4), product.Shape);
            foreach ((int i, int j, ComplexHP value) in product) {
                Assert.AreEqual(a[i, 0] * b[0, j] + a[i, 1] * b[1, j] + a[i, 2] * b[2, j], value);
            }
        }

        [TestMethod]
        public void MatrixVectorProductsUseTheSpecifiedOperandOrder() {
            ComplexMatrixHP matrix = MatrixHPTestCases.Rectangular;
            ComplexVectorHP row = VectorHPTestCases.Components[..2], column = VectorHPTestCases.Components[..3];
            ComplexVectorHP right = matrix * column, left = row * matrix;

            Assert.AreEqual(2, right.Dim);
            Assert.AreEqual(3, left.Dim);
            foreach ((int i, ComplexHP value) in right) {
                Assert.AreEqual(matrix[i, 0] * column[0] + matrix[i, 1] * column[1] + matrix[i, 2] * column[2], value);
            }
            foreach ((int j, ComplexHP value) in left) {
                Assert.AreEqual(row[0] * matrix[0, j] + row[1] * matrix[1, j], value);
            }
        }

        [TestMethod]
        public void TraceSumAndMeanMatchAnalyticResults() {
            ComplexMatrixHP matrix = new ComplexHP[,] { { (1, 2), (3, -4) }, { (-5, 6), (7, 8) } };

            Assert.AreEqual((ComplexHP)(8, 10), matrix.Trace);
            Assert.AreEqual((ComplexHP)(6, 12), matrix.Sum);
            Assert.AreEqual((ComplexHP)(1.5, 3), matrix.Mean);
            Assert.ThrowsExactly<ArithmeticException>(() => _ = MatrixHPTestCases.Rectangular.Trace);
        }

        [TestMethod]
        public void ArithmeticRejectsMismatchedShapes() {
            ComplexMatrixHP matrix = MatrixHPTestCases.Rectangular, other = ComplexMatrixHP.Zero(4, 2);
            ComplexVectorHP vector = ComplexVectorHP.Zero(4);

            Assert.ThrowsExactly<ArgumentException>(() => _ = matrix + other);
            Assert.ThrowsExactly<ArgumentException>(() => _ = matrix - other);
            Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.ElementwiseMul(matrix, other));
            Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.ElementwiseDiv(matrix, other));
            Assert.ThrowsExactly<ArgumentException>(() => _ = matrix * other);
            Assert.ThrowsExactly<ArgumentException>(() => _ = matrix * vector);
            Assert.ThrowsExactly<ArgumentException>(() => _ = vector * matrix);
        }
    }
}
