using ComplexAlgebra;
using DoubleDouble;
using DoubleDoubleComplex;
using static ComplexAlgebraTests.HighPrecisionTestCase;

namespace ComplexAlgebraTests {
    public partial class ComplexMatrixHPTests {
        [TestMethod]
        [DataRow(1, 0)]
        [DataRow(2, 0)]
        [DataRow(3, 0)]
        [DataRow(4, 0)]
        [DataRow(8, 0)]
        [DataRow(16, 0)]
        [DataRow(4, -400)]
        [DataRow(4, 400)]
        public void SquareInverseIsBothALeftAndARightInverse(int size, int exponent) {
            ComplexMatrixHP matrix = ComplexMatrixHP.ScaleB(MatrixHPTestCases.Regular(size, 619 + size), exponent);
            ComplexMatrixHP inverse = matrix.Inverse;
            ComplexMatrixHP identity = ComplexMatrixHP.Identity(size);

            AssertNear(identity, matrix * inverse, operation: "A * inverse");
            AssertNear(identity, inverse * matrix, operation: "inverse * A");
        }

        [TestMethod]
        [DataRow(1)]
        [DataRow(2)]
        [DataRow(3)]
        [DataRow(4)]
        [DataRow(8)]
        [DataRow(16)]
        public void SolveRecoversKnownComplexSolutions(int size) {
            ComplexMatrixHP matrix = MatrixHPTestCases.Regular(size, 715 + size);
            ComplexVectorHP expected = VectorHPTestCases.Dense(size, 916 + size);
            ComplexVectorHP rhs = matrix * expected;
            ComplexVectorHP solution = ComplexMatrixHP.Solve(matrix, rhs);

            AssertNear(expected, solution);
            AssertNear(rhs, matrix * solution, operation: "A * solution");
        }

        [TestMethod]
        [DataRow(false, 0)]
        [DataRow(true, 0)]
        [DataRow(false, -400)]
        [DataRow(true, 400)]
        public void RectangularInverseSatisfiesTheMoorePenroseIdentities(bool wide, int exponent) {
            ComplexMatrixHP tall = new ComplexHP[,] {
                { (1, 2), (2, 3) }, { (3, 4), (1, -2) }, { (qdouble.Pi, -1), (4, 2) }, { (2, 1), (qdouble.E, -3) }
            };
            ComplexMatrixHP matrix = ComplexMatrixHP.ScaleB(wide ? tall.H : tall, exponent);
            ComplexMatrixHP inverse = matrix.Inverse;
            ComplexMatrixHP leftProjector = matrix * inverse, rightProjector = inverse * matrix;

            Assert.AreEqual((matrix.Columns, matrix.Rows), inverse.Shape);
            AssertNear(ComplexMatrixHP.ScaleB(matrix, -exponent), ComplexMatrixHP.ScaleB(leftProjector * matrix, -exponent), operation: "A * A+ * A");
            AssertNear(ComplexMatrixHP.ScaleB(inverse, exponent), ComplexMatrixHP.ScaleB(rightProjector * inverse, exponent), operation: "A+ * A * A+");
            AssertNear(leftProjector.H, leftProjector, operation: "A * A+ adjoint");
            AssertNear(rightProjector.H, rightProjector, operation: "A+ * A adjoint");
            if (wide) {
                AssertNear(ComplexMatrixHP.Identity(matrix.Rows), leftProjector);
            }
            else {
                AssertNear(ComplexMatrixHP.Identity(matrix.Columns), rightProjector);
            }
        }

        [TestMethod]
        public void DeterminantMatchesKnownComplexValuesForSmallAndPivotedMatrices() {
            ComplexMatrixHP one = new ComplexHP[,] { { (qdouble.Pi, qdouble.E) } };
            ComplexMatrixHP two = new ComplexHP[,] { { (1, 1), (2, 1) }, { (3, -1), (4, 2) } };
            ComplexMatrixHP three = new ComplexHP[,] { { 0, 0, (1, 1) }, { (2, -1), 0, 0 }, { 0, (3, 2), 0 } };

            Assert.AreEqual((ComplexHP)(qdouble.Pi, qdouble.E), one.Det);
            Assert.AreEqual((ComplexHP)(-5, 5), two.Det);
            Assert.AreEqual((ComplexHP)(7, 9), three.Det);
            AssertNear((MatrixHPTestCases.Pivoted.Det - (ComplexHP)(55, -15)).Norm);
        }

        [TestMethod]
        public void SingularMatricesHaveZeroDeterminantAndInvalidInverseAndSolution() {
            ComplexMatrixHP matrix = MatrixHPTestCases.Singular;

            Assert.IsTrue(ComplexHP.IsZero(matrix.Det));
            Assert.IsFalse(ComplexMatrixHP.IsRegular(matrix));
            Assert.IsFalse(ComplexMatrixHP.IsValid(matrix.Inverse));
            Assert.IsFalse(ComplexVectorHP.IsValid(ComplexMatrixHP.Solve(matrix, VectorHPTestCases.Components)));
            Assert.IsFalse(ComplexMatrixHP.IsValid(ComplexMatrixHP.Zero(2).Inverse));
        }

        [TestMethod]
        public void SolveRejectsWrongShapeAndReportsNonfiniteInput() {
            ComplexMatrixHP matrix = MatrixHPTestCases.Rectangular;

            Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.Solve(matrix, ComplexVectorHP.Zero(2)));
            Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.Solve(ComplexMatrixHP.Identity(3), ComplexVectorHP.Zero(2)));
            Assert.IsFalse(ComplexVectorHP.IsValid(ComplexMatrixHP.Solve(ComplexMatrixHP.Invalid(2), ComplexVectorHP.Zero(2))));
        }
    }
}
