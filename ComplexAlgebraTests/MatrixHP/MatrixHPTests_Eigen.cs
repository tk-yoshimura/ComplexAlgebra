using ComplexAlgebra;
using DoubleDouble;
using DoubleDoubleComplex;
using static ComplexAlgebraTests.HighPrecisionTestCase;

namespace ComplexAlgebraTests {
    public partial class ComplexMatrixHPTests {
        [TestMethod]
        [DataRow(1)]
        [DataRow(2)]
        [DataRow(3)]
        [DataRow(4)]
        [DataRow(6)]
        [DataRow(8)]
        public void EigenpairsOfDenseMatricesSatisfyTheEigenvectorEquation(int size) {
            AssertEigenpairs(MatrixHPTestCases.Dense(size, size, 1500 + size));
        }

        [TestMethod]
        public void EigenpairsHandleTriangularMatricesInEitherOrientation() {
            ComplexMatrixHP matrix = new ComplexHP[,] { { (1, 2), (qdouble.Pi, -1) }, { 0, (4, 3) } };

            CollectionAssert.AreEqual(new ComplexHP[] { (4, 3), (1, 2) }, ComplexMatrixHP.EigenValues(matrix));
            CollectionAssert.AreEqual(new ComplexHP[] { (4, -3), (1, -2) }, ComplexMatrixHP.EigenValues(matrix.H));
            AssertEigenpairs(matrix);
            AssertEigenpairs(matrix.H);
        }

        [TestMethod]
        public void EigenvaluesPreserveVerySmallComplexCoupling() {
            qdouble small = qdouble.Ldexp(qdouble.One, -150);
            ComplexMatrixHP matrix = new ComplexHP[,] {
                { 1, (0, small) }, { (0, small), 1 }
            };
            ComplexHP[] values = ComplexMatrixHP.EigenValues(matrix);

            Assert.AreEqual((ComplexHP)(1, small), values[0]);
            Assert.AreEqual((ComplexHP)(1, -small), values[1]);
            AssertEigenpairs(matrix);
        }

        [TestMethod]
        public void DiagonalMatricesReturnAnEigenbasisForRepeatedAndZeroValues() {
            ComplexMatrixHP diagonal = ComplexMatrixHP.FromDiagonals([0, (1, 2), (1, 2), (-3, 4)]);
            var (values, vectors) = ComplexMatrixHP.EigenValueVectors(diagonal);

            CollectionAssert.AreEqual(new ComplexHP[] { (-3, 4), (1, 2), (1, 2), 0 }, values);
            ComplexMatrixHP eigenbasis = ComplexMatrixHP.HConcat(vectors);
            Assert.AreEqual(ComplexMatrixHP.Identity(diagonal.Size), eigenbasis.H * eigenbasis);
            AssertEigenpairs(diagonal);
            AssertEigenpairs(ComplexMatrixHP.Zero(3));
        }

        [TestMethod]
        public void EigenpairsCoverSingularAndPositiveHermitianCases() {
            ComplexMatrixHP lower = MatrixHPTestCases.LowerCholeskyFactor;
            ComplexMatrixHP hermitian = lower * lower.H;

            AssertEigenpairs(MatrixHPTestCases.Singular);
            AssertEigenpairs(hermitian);
            foreach (ComplexHP value in ComplexMatrixHP.EigenValues(hermitian)) {
                Assert.IsTrue(value.R > 0);
                AssertNear(qdouble.Abs(value.I));
            }
        }

        [TestMethod]
        public void EigenRejectsRectangularAndEmptyInputsAndReportsNonfiniteInput() {
            ComplexMatrixHP empty = new ComplexHP[0, 0];
            var (values, vectors) = ComplexMatrixHP.EigenValueVectors(ComplexMatrixHP.Invalid(2));

            Assert.HasCount(2, values);
            Assert.HasCount(2, vectors);
            Assert.IsTrue(values.All(ComplexHP.IsNaN));
            Assert.IsTrue(vectors.All(v => !ComplexVectorHP.IsValid(v)));
            Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.EigenValues(MatrixHPTestCases.Rectangular));
            Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.EigenValueVectors(empty));
        }

        private static void AssertEigenpairs(ComplexMatrixHP matrix) {
            var (values, vectors) = ComplexMatrixHP.EigenValueVectors(matrix);
            Assert.HasCount(matrix.Size, values);
            Assert.HasCount(matrix.Size, vectors);
            CollectionAssert.AreEqual(values, ComplexMatrixHP.EigenValues(matrix));
            qdouble scale = qdouble.Max(qdouble.One, matrix.Norm);
            ComplexHP sum = ComplexHP.Zero;

            for (int i = 0; i < values.Length; i++) {
                AssertNear(qdouble.Abs(vectors[i].Norm - 1), operation: $"Eigenvector {i} norm");
                AssertNear((matrix * vectors[i] - values[i] * vectors[i]).Norm / scale, 1e-56, $"Eigenpair {i}");
                if (i > 0) {
                    Assert.IsTrue(values[i - 1].Norm >= values[i].Norm);
                }
                sum += values[i];
            }
            AssertNear((matrix.Trace - sum).Norm / scale, 1e-56, "Sum of eigenvalues");
        }
    }
}
