using Algebra;
using ComplexAlgebra;
using DoubleDouble;
using DoubleDoubleComplex;
using System.Globalization;
using static ComplexAlgebraTests.HighPrecisionTestCase;

namespace ComplexAlgebraTests {
    [TestClass]
    public partial class ComplexMatrixHPTests {
        [TestMethod]
        public void CreateFromComplexArrayAndRealImaginaryMatrices() {
            ComplexMatrixHP matrix = MatrixHPTestCases.Rectangular;
            MatrixHP real = new qdouble[,] { { qdouble.Pi, -2, 3 }, { 4, 5, qdouble.E } };
            MatrixHP imaginary = new qdouble[,] { { 2, qdouble.E, -4 }, { -1, 3, -2 } };

            Assert.AreEqual((2, 3), matrix.Shape);
            Assert.AreEqual((ComplexHP)(qdouble.Pi, 2), matrix[0, 0]);
            Assert.AreEqual(real, matrix.R);
            Assert.AreEqual(imaginary, matrix.I);
            Assert.AreEqual(matrix, new ComplexMatrixHP(real, imaginary));
            Assert.AreEqual(matrix, new ComplexMatrixHP((ComplexHP[,])matrix));
            Assert.ThrowsExactly<ArgumentException>(() => new ComplexMatrixHP(real, MatrixHP.Zero(3, 2)));
            Assert.ThrowsExactly<ArithmeticException>(() => _ = matrix.Size);
        }

        [TestMethod]
        public void CopyCloneAndArrayConversionsHaveIndependentStorage() {
            ComplexHP[,] source = MatrixHPTestCases.Rectangular;
            ComplexMatrixHP matrix = source;
            ComplexMatrixHP copy = matrix.Copy(), clone = (ComplexMatrixHP)matrix.Clone();
            ComplexHP[,] exported = matrix;

            Assert.IsTrue(matrix == copy);
            Assert.AreEqual(matrix.GetHashCode(), copy.GetHashCode());
            source[0, 0] = copy[0, 1] = clone[1, 0] = exported[1, 2] = 9;

            Assert.AreEqual(MatrixHPTestCases.Rectangular, matrix);
            Assert.IsTrue(copy != matrix);
            Assert.AreNotEqual(clone, matrix);
        }

        [TestMethod]
        public void ConversionsBetweenPrecisionsPreserveRepresentableComponents() {
            ComplexMatrix standard = new Complex[,] { { (2, 1), (1, -2) }, { (3, -1), 4 } };
            ComplexMatrixHP widened = standard;
            MatrixHP real = new qdouble[,] { { qdouble.Pi, qdouble.E }, { 1, 2 } };
            ComplexMatrixHP fromReal = real;

            Assert.AreEqual(standard, (ComplexMatrix)widened);
            Assert.AreEqual(real, fromReal.R);
            Assert.IsTrue(MatrixHP.IsZero(fromReal.I));
            Assert.AreNotEqual(qdouble.Pi, (qdouble)((ComplexMatrix)fromReal)[0, 0].R);
        }

        [TestMethod]
        public void ConjugateTransposeAndAdjointHaveTheExpectedShapesAndValues() {
            ComplexMatrixHP matrix = MatrixHPTestCases.Rectangular;
            ComplexMatrixHP conjugate = matrix.Conj, transpose = matrix.T, adjoint = matrix.H;

            Assert.AreEqual((2, 3), conjugate.Shape);
            Assert.AreEqual((3, 2), transpose.Shape);
            Assert.AreEqual((3, 2), adjoint.Shape);
            foreach ((int i, int j, ComplexHP value) in matrix) {
                Assert.AreEqual(value.Conj, conjugate[i, j]);
                Assert.AreEqual(value, transpose[j, i]);
                Assert.AreEqual(value.Conj, adjoint[j, i]);
            }
            Assert.AreEqual(matrix, adjoint.H);
        }

        [TestMethod]
        public void SymmetryAndHermitianPredicatesTestTheCorrectComponents() {
            ComplexMatrixHP hermitian = new ComplexHP[,] { { qdouble.Pi, (1, 2) }, { (1, -2), qdouble.E } };
            ComplexMatrixHP symmetric = new ComplexHP[,] { { qdouble.Pi, (1, 2) }, { (1, 2), qdouble.E } };

            Assert.IsTrue(ComplexMatrixHP.IsHermitian(hermitian));
            Assert.IsFalse(ComplexMatrixHP.IsSymmetric(hermitian));
            Assert.IsTrue(ComplexMatrixHP.IsSymmetric(symmetric));
            Assert.IsFalse(ComplexMatrixHP.IsHermitian(symmetric));
            hermitian[0, 0] = (qdouble.Pi, qdouble.E);
            Assert.IsFalse(ComplexMatrixHP.IsHermitian(hermitian));
            Assert.IsFalse(ComplexMatrixHP.IsHermitian(MatrixHPTestCases.Rectangular));
        }

        [TestMethod]
        public void RowsColumnsAndFlattenUseRowMajorOrder() {
            ComplexMatrixHP matrix = MatrixHPTestCases.Rectangular;
            ComplexVectorHP firstRow = new ComplexHP[] { (qdouble.Pi, 2), (-2, qdouble.E), (3, -4) };
            ComplexVectorHP lastColumn = new ComplexHP[] { (3, -4), (qdouble.E, -2) };
            ComplexVectorHP flattened = new ComplexHP[] { (qdouble.Pi, 2), (-2, qdouble.E), (3, -4), (4, -1), (5, 3), (qdouble.E, -2) };

            Assert.AreEqual(firstRow, matrix.Horizontal(0));
            Assert.AreEqual(firstRow, matrix.Horizontals[0]);
            Assert.AreEqual(lastColumn, matrix.Vertical(2));
            Assert.AreEqual(lastColumn, matrix.Verticals[2]);
            Assert.AreEqual(flattened, ComplexMatrixHP.Flatten(matrix));
            CollectionAssert.AreEqual((ComplexHP[])flattened, matrix.Select(item => item.val).ToArray());
        }

        [TestMethod]
        public void GridIncludesBothEndpointsAndRejectsReversedRanges() {
            ComplexMatrixHP grid = ComplexMatrixHP.Grid((-1, 1), (2, 3));
            ComplexMatrixHP expected = new ComplexHP[,] {
                { (-1, 2), (-1, 3) }, { (0, 2), (0, 3) }, { (1, 2), (1, 3) }
            };

            Assert.AreEqual(expected, grid);
            Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.Grid((1, -1), (2, 3)));
            Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.Grid((-1, 1), (3, 2)));
        }

        [TestMethod]
        public void DiagonalFactoriesAndPredicatesUseComplexValues() {
            ComplexHP[] entries = [qdouble.Pi, (0, qdouble.E), -1];
            ComplexMatrixHP diagonal = ComplexMatrixHP.FromDiagonals(entries);

            CollectionAssert.AreEqual(entries, diagonal.Diagonals);
            Assert.IsTrue(ComplexMatrixHP.IsDiagonal(diagonal));
            Assert.IsTrue(ComplexMatrixHP.IsIdentity(ComplexMatrixHP.Identity(3)));
            Assert.IsFalse(ComplexMatrixHP.IsIdentity(diagonal));
            Assert.IsTrue(ComplexMatrixHP.IsZero(ComplexMatrixHP.Zero(3, 2)));
            Assert.IsFalse(ComplexMatrixHP.IsDiagonal(MatrixHPTestCases.Rectangular));
            Assert.ThrowsExactly<ArithmeticException>(() => _ = MatrixHPTestCases.Rectangular.Diagonals);
            diagonal[0, 1] = (0, qdouble.E);
            Assert.IsFalse(ComplexMatrixHP.IsDiagonal(diagonal));
        }

        [TestMethod]
        [DataRow(-600)]
        [DataRow(0)]
        [DataRow(600)]
        public void NormUsesScalingAcrossTheExponentRange(int exponent) {
            ComplexMatrixHP matrix = new ComplexHP[,] { { (3, 4), (0, 12) } };
            ComplexMatrixHP scaled = ComplexMatrixHP.ScaleB(matrix, exponent);

            Assert.AreEqual((qdouble)169, matrix.SquareNorm);
            AssertNear(qdouble.Abs(qdouble.Ldexp(scaled.Norm, -exponent) / 13 - 1));
            AssertNear(matrix, ComplexMatrixHP.ScaleB(scaled, -exponent));
        }

        [TestMethod]
        public void ValidityPredicatesDistinguishZerosInfinitiesAndNaNs() {
            ComplexMatrixHP zero = ComplexMatrixHP.Zero(2);
            ComplexMatrixHP infinity = ComplexMatrixHP.Fill(2, 3, (1, qdouble.PositiveInfinity));
            ComplexMatrixHP invalid = ComplexMatrixHP.Invalid(2, 3);

            Assert.IsTrue(ComplexMatrixHP.IsFinite(zero));
            Assert.IsTrue(ComplexMatrixHP.IsValid(infinity));
            Assert.IsTrue(ComplexMatrixHP.IsInfinity(infinity));
            Assert.IsFalse(ComplexMatrixHP.IsFinite(infinity));
            Assert.IsTrue(qdouble.IsPositiveInfinity(infinity.Norm));
            Assert.IsFalse(ComplexMatrixHP.IsValid(invalid));
            Assert.IsFalse(ComplexMatrixHP.IsInfinity(invalid));
            Assert.IsTrue(qdouble.IsNaN(invalid.Norm));
        }

        [TestMethod]
        public void FormatUsesTheHighPrecisionComponents() {
            ComplexMatrixHP matrix = MatrixHPTestCases.Rectangular;
            string[] rows = matrix.Horizontals.Select(row => row.ToString("e20", CultureInfo.InvariantCulture)).ToArray();

            Assert.AreEqual($"[ {string.Join(", ", rows)} ]", matrix.ToString("e20", CultureInfo.InvariantCulture));
            Assert.AreEqual("invalid", ComplexMatrixHP.Invalid(2).ToString());
        }
    }
}
