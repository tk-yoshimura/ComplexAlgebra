using Algebra;
using ComplexAlgebra;
using DoubleDouble;
using DoubleDoubleComplex;
using static ComplexAlgebraTests.HighPrecisionTestCase;

namespace ComplexAlgebraTests {
    public partial class ComplexMatrixHPTests {
        [TestMethod]
        public void LuUsesPermutationAndTriangularFactorsToReconstructTheMatrix() {
            ComplexMatrixHP matrix = MatrixHPTestCases.Pivoted;
            var (p, lower, upper) = ComplexMatrixHP.LU(matrix);

            Assert.IsFalse(MatrixHP.IsIdentity(p));
            Assert.IsTrue(MatrixHP.IsIdentity(p * p.T));
            AssertNear((ComplexMatrixHP)p * matrix, lower * upper, operation: "P * A = L * U");
            AssertTriangular(lower, upper: false);
            AssertTriangular(upper, upper: true);
            foreach (ComplexHP entry in lower.Diagonals) {
                Assert.AreEqual(ComplexHP.One, entry);
            }
        }

        [TestMethod]
        public void LuReportsSingularAndNonfiniteInputs() {
            var (_, singularLower, singularUpper) = ComplexMatrixHP.LU(MatrixHPTestCases.Singular);
            var (_, invalidLower, invalidUpper) = ComplexMatrixHP.LU(ComplexMatrixHP.Invalid(3));

            Assert.IsFalse(ComplexMatrixHP.IsValid(singularLower));
            Assert.IsTrue(ComplexMatrixHP.IsZero(singularUpper));
            Assert.IsFalse(ComplexMatrixHP.IsValid(invalidLower));
            Assert.IsFalse(ComplexMatrixHP.IsValid(invalidUpper));
            Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.LU(MatrixHPTestCases.Rectangular));
        }

        [TestMethod]
        [DataRow(1)]
        [DataRow(4)]
        [DataRow(8)]
        [DataRow(12)]
        public void QrHasAUnitaryFactorAndReconstructsDenseMatrices(int size) {
            ComplexMatrixHP matrix = MatrixHPTestCases.Dense(size, size, 821 + size);

            AssertQr(matrix);
        }

        [TestMethod]
        public void QrReconstructsRankDeficientAndZeroMatrices() {
            AssertQr(MatrixHPTestCases.Singular);
            AssertQr(ComplexMatrixHP.Zero(3));
            AssertQr(new ComplexMatrixHP(new ComplexHP[,] {
                { 0, (1, 2), 3 }, { 0, 0, (4, 5) }, { 0, (6, -1), 7 }
            }));
        }

        [TestMethod]
        public void QrRejectsRectanglesAndReportsNonfiniteInput() {
            var (q, r) = ComplexMatrixHP.QR(ComplexMatrixHP.Invalid(3));

            Assert.IsFalse(ComplexMatrixHP.IsValid(q));
            Assert.IsFalse(ComplexMatrixHP.IsValid(r));
            Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.QR(MatrixHPTestCases.Rectangular));
        }

        [TestMethod]
        [DataRow(-400)]
        [DataRow(0)]
        [DataRow(400)]
        public void CholeskyRecoversTheKnownLowerFactor(int exponent) {
            ComplexMatrixHP expected = MatrixHPTestCases.LowerCholeskyFactor;
            ComplexMatrixHP matrix = ComplexMatrixHP.ScaleB(expected * expected.H, exponent);
            ComplexMatrixHP lower = ComplexMatrixHP.Cholesky(matrix);

            AssertTriangular(lower, upper: false);
            foreach (ComplexHP value in lower.Diagonals) {
                Assert.IsTrue(qdouble.IsZero(value.I));
                Assert.IsTrue(value.R > 0);
            }
            AssertNear(expected, ComplexMatrixHP.ScaleB(lower, -exponent / 2));
            AssertNear(ComplexMatrixHP.ScaleB(matrix, -exponent), ComplexMatrixHP.ScaleB(lower * lower.H, -exponent));
        }

        [TestMethod]
        public void CholeskyInverseAndSolveAgreeWithKnownSolutions() {
            ComplexMatrixHP lower = MatrixHPTestCases.LowerCholeskyFactor;
            ComplexMatrixHP matrix = lower * lower.H;
            ComplexMatrixHP inverse = ComplexMatrixHP.InversePositiveHermitian(matrix);
            ComplexVectorHP expected = VectorHPTestCases.Components[..3];

            AssertNear(ComplexMatrixHP.Identity(3), matrix * inverse);
            AssertNear(ComplexMatrixHP.Identity(3), inverse * matrix);
            Assert.IsTrue(ComplexMatrixHP.IsHermitian(inverse));
            AssertNear(expected, ComplexMatrixHP.SolvePositiveHermitian(matrix, matrix * expected));
        }

        [TestMethod]
        public void CholeskyReportsNonHermitianIndefiniteAndNonfiniteMatrices() {
            ComplexMatrixHP nonHermitian = new ComplexHP[,] { { 1, (2, 1) }, { 0, 2 } };
            ComplexMatrixHP indefinite = new ComplexHP[,] { { 1, (2, 1) }, { (2, -1), 1 } };

            Assert.IsFalse(ComplexMatrixHP.IsValid(ComplexMatrixHP.Cholesky(nonHermitian)));
            Assert.IsFalse(ComplexMatrixHP.IsValid(ComplexMatrixHP.Cholesky(indefinite)));
            Assert.IsFalse(ComplexMatrixHP.IsValid(ComplexMatrixHP.Cholesky(ComplexMatrixHP.Invalid(2))));
            Assert.IsFalse(ComplexMatrixHP.IsValid(ComplexMatrixHP.InversePositiveHermitian(indefinite)));
            Assert.IsFalse(ComplexVectorHP.IsValid(ComplexMatrixHP.SolvePositiveHermitian(indefinite, ComplexVectorHP.Fill(2, 1))));
            Assert.IsTrue(ComplexMatrixHP.IsZero(ComplexMatrixHP.Cholesky(ComplexMatrixHP.Zero(2))));
            Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.Cholesky(MatrixHPTestCases.Rectangular));
        }

        private static void AssertQr(ComplexMatrixHP matrix) {
            var (q, r) = ComplexMatrixHP.QR(matrix);

            AssertTriangular(r, upper: true);
            AssertNear(matrix, q * r, operation: "Q * R");
            AssertNear(ComplexMatrixHP.Identity(matrix.Rows), q.H * q, operation: "Q.H * Q");
        }

        private static void AssertTriangular(ComplexMatrixHP matrix, bool upper) {
            foreach ((int i, int j, ComplexHP value) in matrix) {
                if (upper ? i > j : i < j) {
                    Assert.IsTrue(ComplexHP.IsZero(value), $"Unexpected value at ({i}, {j}): {value}.");
                }
            }
        }
    }
}
