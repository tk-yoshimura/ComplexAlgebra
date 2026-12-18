using ComplexAlgebra;
using DoubleDouble;
using DoubleDoubleComplex;
using static ComplexAlgebraTests.HighPrecisionTestCase;

namespace ComplexAlgebraTests {
    public partial class ComplexMatrixHPTests {
        [TestMethod]
        [DataRow(1, 1)]
        [DataRow(1, 5)]
        [DataRow(5, 1)]
        [DataRow(4, 4)]
        [DataRow(5, 4)]
        [DataRow(4, 5)]
        [DataRow(8, 8)]
        public void SvdReconstructsDenseSquareTallAndWideMatrices(int rows, int columns) {
            ComplexMatrixHP matrix = MatrixHPTestCases.Dense(rows, columns, 641 + 10 * rows + columns);

            AssertSvd(matrix);
        }

        [TestMethod]
        public void SvdReturnsAFullUnitaryBasisForRankDeficientMatrices() {
            ComplexMatrixHP rankOne = MatrixHPTestCases.RankOne;

            Assert.IsTrue(ComplexHP.IsZero(AssertSvd(rankOne)[1]));
            Assert.IsTrue(ComplexHP.IsZero(AssertSvd(rankOne.H)[1]));
            Assert.IsTrue(ComplexVectorHP.IsZero(AssertSvd(ComplexMatrixHP.Zero(3, 2))));
            Assert.IsTrue(ComplexVectorHP.IsZero(AssertSvd(ComplexMatrixHP.Zero(2, 3))));
        }

        [TestMethod]
        public void SvdReturnsRealNonnegativeRepeatedSingularValues() {
            ComplexMatrixHP unitary = new ComplexHP[,] { { 0, (0, 1) }, { 1, 0 } };

            AssertNear(new ComplexVectorHP(3, 3), AssertSvd(3 * unitary));
            AssertNear(new ComplexVectorHP(1, 1), AssertSvd(unitary));
        }

        [TestMethod]
        [DataRow(-400)]
        [DataRow(0)]
        [DataRow(400)]
        public void SvdRetainsSmallSingularValuesAcrossScaling(int exponent) {
            qdouble small = qdouble.Ldexp(qdouble.One, -150), large = qdouble.Pi;
            ComplexMatrixHP diagonal = ComplexMatrixHP.FromDiagonals([(0, large), (0, small)]);
            ComplexVectorHP singularValues = AssertSvd(ComplexMatrixHP.ScaleB(diagonal, exponent));

            AssertNear(qdouble.Abs(qdouble.Ldexp(singularValues[0].R, -exponent) / large - 1));
            AssertNear(qdouble.Abs(qdouble.Ldexp(singularValues[1].R, -exponent) / small - 1));
        }

        [TestMethod]
        public void SvdRejectsEmptyMatricesAndReportsNonfiniteInputs() {
            var (u, s, v) = ComplexMatrixHP.SVD(ComplexMatrixHP.Invalid(2, 3));

            Assert.AreEqual((2, 2), u.Shape);
            Assert.AreEqual((3, 3), v.Shape);
            Assert.AreEqual(2, s.Dim);
            Assert.IsFalse(ComplexMatrixHP.IsValid(u));
            Assert.IsFalse(ComplexVectorHP.IsValid(s));
            Assert.IsFalse(ComplexMatrixHP.IsValid(v));
            Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.SVD(new ComplexMatrixHP(new ComplexHP[0, 2])));
        }

        private static ComplexVectorHP AssertSvd(ComplexMatrixHP matrix) {
            var (u, s, v) = ComplexMatrixHP.SVD(matrix);

            Assert.AreEqual((matrix.Rows, matrix.Rows), u.Shape);
            Assert.AreEqual((matrix.Columns, matrix.Columns), v.Shape);
            Assert.AreEqual(int.Min(matrix.Rows, matrix.Columns), s.Dim);
            int exponent = ComplexMatrixHP.IsZero(matrix) ? 0 : matrix.MaxExponent;
            ComplexMatrixHP diagonal = ComplexMatrixHP.Zero(matrix.Rows, matrix.Columns);
            for (int i = 0; i < s.Dim; i++) {
                Assert.IsTrue(qdouble.IsZero(s[i].I));
                Assert.IsTrue(s[i].R >= 0);
                if (i > 0) {
                    Assert.IsTrue(s[i - 1].R >= s[i].R);
                }
                diagonal[i, i] = ComplexHP.Ldexp(s[i], -exponent);
            }

            AssertNear(ComplexMatrixHP.ScaleB(matrix, -exponent), u * diagonal * v.H, operation: "U * Σ * V.H");
            AssertNear(ComplexMatrixHP.Identity(matrix.Rows), u.H * u, operation: "U.H * U");
            AssertNear(ComplexMatrixHP.Identity(matrix.Columns), v.H * v, operation: "V.H * V");
            return s;
        }
    }
}
