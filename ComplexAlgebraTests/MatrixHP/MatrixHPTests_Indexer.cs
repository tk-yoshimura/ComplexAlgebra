using ComplexAlgebra;
using DoubleDouble;
using DoubleDoubleComplex;

namespace ComplexAlgebraTests {
    public partial class ComplexMatrixHPTests {
        [TestMethod]
        public void RangeGettersSliceRowsColumnsAndRectanglesFromEitherEnd() {
            ComplexMatrixHP matrix = MatrixHPTestCases.Rectangular;
            ComplexMatrixHP block = matrix[.., ^2..];
            ComplexMatrixHP expected = new ComplexHP[,] { { (-2, qdouble.E), (3, -4) }, { (5, 3), (qdouble.E, -2) } };

            Assert.AreEqual(expected, block);
            Assert.AreEqual(new ComplexVectorHP((ComplexHP)(5, 3), (qdouble.E, -2)), matrix[^1, ^2..]);
            Assert.AreEqual(new ComplexVectorHP((ComplexHP)(3, -4), (qdouble.E, -2)), matrix[.., ^1]);
            Assert.AreEqual((ComplexHP)(qdouble.E, -2), matrix[^1, ^1]);
            Assert.AreEqual((2, 0), matrix[.., 1..1].Shape);
            block[0, 0] = 0;
            Assert.AreEqual((ComplexHP)(-2, qdouble.E), matrix[0, 1]);
        }

        [TestMethod]
        public void RangeSettersWriteOnlyTheSelectedRowsAndColumns() {
            ComplexMatrixHP matrix = MatrixHPTestCases.Rectangular;
            matrix[.., 1..] = new ComplexHP[,] { { 1, 2 }, { 3, 4 } };
            matrix[^1, ..2] = new ComplexVectorHP(5, qdouble.Pi);
            matrix[.., ^1] = new ComplexVectorHP(qdouble.E, 6);
            matrix[^1, ^1] = (7, -1);

            ComplexMatrixHP expected = new ComplexHP[,] {
                { (qdouble.Pi, 2), 1, qdouble.E }, { 5, qdouble.Pi, (7, -1) }
            };
            Assert.AreEqual(expected, matrix);
        }

        [TestMethod]
        public void RangeSettersRejectIncorrectShapes() {
            ComplexMatrixHP matrix = MatrixHPTestCases.Rectangular;

            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => matrix[.., 1..] = ComplexMatrixHP.Zero(1, 2));
            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => matrix[.., 1..] = ComplexMatrixHP.Zero(2, 1));
            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => matrix[0, ..] = ComplexVectorHP.Zero(2));
            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => matrix[.., 0] = ComplexVectorHP.Zero(3));
            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => _ = matrix[..^4, ..]);
        }

        [TestMethod]
        public void IndexListsPreserveOrderAndHandleRepeatedRowsAndColumns() {
            ComplexMatrixHP matrix = MatrixHPTestCases.Rectangular;
            int[] rows = [1, 0, 1], columns = [2, 0];
            ComplexMatrixHP expected = new ComplexHP[,] {
                { (qdouble.E, -2), (4, -1) }, { (3, -4), (qdouble.Pi, 2) }, { (qdouble.E, -2), (4, -1) }
            };

            Assert.AreEqual(expected, matrix[rows, columns]);
            matrix[rows, columns] = new ComplexHP[,] { { 1, 2 }, { 3, 4 }, { 5, 6 } };
            Assert.AreEqual(new ComplexMatrixHP(new ComplexHP[,] { { 4, (-2, qdouble.E), 3 }, { 6, (5, 3), 5 } }), matrix);
            Assert.ThrowsExactly<ArgumentException>(() => matrix[rows, columns] = ComplexMatrixHP.Zero(2, 2));
        }

        [TestMethod]
        public void MixedListAndRangeIndexesReadAndWriteInTheSpecifiedOrder() {
            ComplexMatrixHP matrix = MatrixHPTestCases.Rectangular;
            IEnumerable<int> rows = Enumerable.Range(0, 2).Reverse(), columns = new List<int> { 2, 0 };
            ComplexMatrixHP byRows = new ComplexHP[,] { { (5, 3), (qdouble.E, -2) }, { (-2, qdouble.E), (3, -4) } };
            ComplexMatrixHP byColumns = new ComplexHP[,] { { (3, -4), (qdouble.Pi, 2) } };

            Assert.AreEqual(byRows, matrix[rows, 1..]);
            Assert.AreEqual(byColumns, matrix[..1, columns]);
            Assert.AreEqual(new ComplexMatrixHP(new ComplexHP[,] { { (qdouble.E, -2), (4, -1) }, { (3, -4), (qdouble.Pi, 2) } }),
                matrix[rows, columns]);

            matrix[rows, 1..] = new ComplexHP[,] { { 1, 2 }, { 3, 4 } };
            matrix[..1, columns] = new ComplexHP[,] { { 5, 6 } };

            Assert.AreEqual(new ComplexMatrixHP(new ComplexHP[,] { { 6, 3, 5 }, { (4, -1), 1, 2 } }), matrix);
            Assert.ThrowsExactly<ArgumentException>(() => matrix[rows, 1..] = ComplexMatrixHP.Zero(1, 2));
            Assert.ThrowsExactly<ArgumentException>(() => matrix[..1, columns] = ComplexMatrixHP.Zero(1, 1));
        }
    }
}
