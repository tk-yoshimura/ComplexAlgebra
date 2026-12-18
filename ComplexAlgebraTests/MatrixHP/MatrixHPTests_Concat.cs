using Algebra;
using ComplexAlgebra;
using DoubleDouble;
using DoubleDoubleComplex;

namespace ComplexAlgebraTests {
    public partial class ComplexMatrixHPTests {
        [TestMethod]
        public void ConcatCombinesTypedMatrixBlocksOfDifferentSizes() {
            ComplexMatrixHP a = MatrixHPTestCases.Rectangular;
            ComplexMatrixHP b = new ComplexHP[,] { { 9 }, { 8 } };
            ComplexMatrixHP c = new ComplexHP[,] { { 7, 6, 5 } };
            ComplexMatrixHP d = new ComplexHP[,] { { (qdouble.Pi, -1) } };
            ComplexMatrixHP expected = new ComplexHP[,] {
                { (qdouble.Pi, 2), (-2, qdouble.E), (3, -4), 9 },
                { (4, -1), (5, 3), (qdouble.E, -2), 8 },
                { 7, 6, 5, (qdouble.Pi, -1) }
            };

            Assert.AreEqual(expected, ComplexMatrixHP.Concat(new ComplexMatrixHP[,] { { a, b }, { c, d } }));
        }

        [TestMethod]
        public void MixedConcatCombinesComplexAndRealMatricesAndVectors() {
            ComplexMatrixHP a = MatrixHPTestCases.Rectangular;
            ComplexVectorHP b = new ComplexVectorHP((ComplexHP)(6, -1), (7, -2));
            MatrixHP c = new qdouble[,] { { qdouble.E, 8, 9 } };
            ComplexMatrixHP expected = new ComplexHP[,] {
                { (qdouble.Pi, 2), (-2, qdouble.E), (3, -4), (6, -1) },
                { (4, -1), (5, 3), (qdouble.E, -2), (7, -2) },
                { qdouble.E, 8, 9, (10, qdouble.Parse("1e-40")) }
            };

            Assert.AreEqual(expected, ComplexMatrixHP.Concat(new object[,] { { a, b }, { c, "10+1e-40i" } }));
        }

        [TestMethod]
        public void MixedConcatWidensStandardBlocksAndHandlesRealAndComplexScalars() {
            Matrix a = new ddouble[,] { { 1, 2 }, { 3, 4 } };
            Vector b = new(5, 6);
            ComplexVector c = new Complex[] { (7, -1), (8, 1) };
            ComplexMatrix d = new Complex[,] { { (9, -2), (10, 2) } };
            ComplexMatrixHP expected = new ComplexHP[,] {
                { 1, 2, 5, (7, -1) },
                { 3, 4, 6, (8, 1) },
                { (9, -2), (10, 2), (11, -3), (12, 4) }
            };

            Assert.AreEqual(expected, ComplexMatrixHP.Concat(new object[,] {
                { a, b, c }, { d, (Complex)(11, -3), new System.Numerics.Complex(12, 4) }
            }));
            Assert.AreEqual(new ComplexMatrixHP(new ComplexHP[,] { { qdouble.E, 1, 2, 3, 4, (qdouble)(ddouble)long.MaxValue } }),
                ComplexMatrixHP.Concat(new object[,] { { qdouble.E, (ddouble)1, 2d, 3f, 4, long.MaxValue } }));
        }

        [TestMethod]
        public void HorizontalConcatAcceptsMatricesAndVectors() {
            ComplexMatrixHP a = MatrixHPTestCases.Rectangular;
            ComplexVectorHP b = new ComplexVectorHP((ComplexHP)(6, -1), (7, -2));
            ComplexMatrixHP expected = new ComplexHP[,] {
                { (qdouble.Pi, 2), (-2, qdouble.E), (3, -4), (6, -1) },
                { (4, -1), (5, 3), (qdouble.E, -2), (7, -2) }
            };

            Assert.AreEqual(expected, ComplexMatrixHP.HConcat(a, b.Vertical));
            Assert.AreEqual(expected, ComplexMatrixHP.HConcat(a.Verticals[0], a.Verticals[1], a.Verticals[2], b));
        }

        [TestMethod]
        public void VerticalConcatAcceptsMatricesAndVectors() {
            ComplexMatrixHP a = MatrixHPTestCases.Rectangular;
            ComplexVectorHP b = new(7, qdouble.Pi, 9);
            ComplexMatrixHP expected = new ComplexHP[,] {
                { (qdouble.Pi, 2), (-2, qdouble.E), (3, -4) },
                { (4, -1), (5, 3), (qdouble.E, -2) },
                { 7, qdouble.Pi, 9 }
            };

            Assert.AreEqual(expected, ComplexMatrixHP.VConcat(a, b.Horizontal));
            Assert.AreEqual(expected, ComplexMatrixHP.VConcat(a.Horizontals[0], a.Horizontals[1], b));
        }

        [TestMethod]
        public void ConcatRejectsMismatchedEmptyOrUnsupportedBlocks() {
            ComplexMatrixHP a = MatrixHPTestCases.Rectangular;
            ComplexMatrixHP b = ComplexMatrixHP.Zero(3, 2);

            Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.Concat(new ComplexMatrixHP[,] { { a, b } }));
            Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.Concat(new object[,] { { a }, { b } }));
            Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.Concat(new object[,] { { true } }));
            Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.Concat(new object[0, 0]));
            Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.Concat(new ComplexMatrixHP[0, 0]));
            Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.HConcat(a, b));
            Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.VConcat(a, b));
            Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.HConcat(ComplexVectorHP.Zero(2), ComplexVectorHP.Zero(3)));
            Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.VConcat(ComplexVectorHP.Zero(2), ComplexVectorHP.Zero(3)));
        }
    }
}
