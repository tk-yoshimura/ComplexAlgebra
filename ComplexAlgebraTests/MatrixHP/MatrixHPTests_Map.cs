using ComplexAlgebra;
using DoubleDoubleComplex;

namespace ComplexAlgebraTests {
    public partial class ComplexMatrixHPTests {
        [TestMethod]
        public void FuncMapsUpToFourMatricesElementByElement() {
            ComplexMatrixHP a = MatrixHPTestCases.Rectangular, b = MatrixHPTestCases.Dense(2, 3, 710);
            ComplexMatrixHP c = MatrixHPTestCases.Dense(2, 3, 820), d = MatrixHPTestCases.Dense(2, 3, 930);
            Func<ComplexHP, ComplexHP> conjugate = ComplexHP.Conjugate;
            Func<ComplexHP, ComplexHP, ComplexHP> add = (x, y) => x + 2 * y;
            Func<ComplexHP, ComplexHP, ComplexHP, ComplexHP> addThree = (x, y, z) => x + 2 * y + 4 * z;
            Func<ComplexHP, ComplexHP, ComplexHP, ComplexHP, ComplexHP> addFour = (x, y, z, w) => x + 2 * y + 4 * z + 8 * w;
            ComplexMatrixHP one = (conjugate, a), two = (add, (a, b)), three = (addThree, (a, b, c)), four = (addFour, (a, b, c, d));

            foreach ((int i, int j, ComplexHP value) in a) {
                Assert.AreEqual(value.Conj, one[i, j]);
                Assert.AreEqual(value + 2 * b[i, j], two[i, j]);
                Assert.AreEqual(value + 2 * b[i, j] + 4 * c[i, j], three[i, j]);
                Assert.AreEqual(value + 2 * b[i, j] + 4 * c[i, j] + 8 * d[i, j], four[i, j]);
            }
        }

        [TestMethod]
        [DataRow(0, 1, 3)]
        [DataRow(1, 2, 4)]
        [DataRow(2, 1, 3)]
        [DataRow(3, 2, 4)]
        public void FuncRejectsMismatchesInEitherAxisOrAnyArgument(int position, int rows, int columns) {
            ComplexMatrixHP a = MatrixHPTestCases.Rectangular;
            ComplexMatrixHP[] inputs = [a, a, a, a];
            inputs[position] = ComplexMatrixHP.Zero(rows, columns);

            if (position < 2) {
                Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.Func((x, y) => x + y, inputs[0], inputs[1]));
            }
            if (position < 3) {
                Assert.ThrowsExactly<ArgumentException>(() => ComplexMatrixHP.Func((x, y, z) => x + y + z, inputs[0], inputs[1], inputs[2]));
            }
            Assert.ThrowsExactly<ArgumentException>(() =>
                ComplexMatrixHP.Func((x, y, z, w) => x + y + z + w, inputs[0], inputs[1], inputs[2], inputs[3]));
        }

        [TestMethod]
        public void MapFormsEveryPairOfRowAndColumnVectorElements() {
            ComplexVectorHP rows = VectorHPTestCases.Components[..2], columns = VectorHPTestCases.Sequence[..3];
            Func<ComplexHP, ComplexHP, ComplexHP> subtract = (r, c) => r - c;
            ComplexMatrixHP mapped = (subtract, rows, columns);

            Assert.AreEqual((2, 3), mapped.Shape);
            for (int i = 0; i < rows.Dim; i++) {
                for (int j = 0; j < columns.Dim; j++) {
                    Assert.AreEqual(rows[i] - columns[j], mapped[i, j]);
                }
            }
        }

        [TestMethod]
        public void PredicatesVisitAllRowsAndColumns() {
            ComplexMatrixHP matrix = MatrixHPTestCases.Rectangular;

            Assert.IsTrue(ComplexMatrixHP.All(matrix, ComplexHP.IsFinite));
            Assert.IsFalse(ComplexMatrixHP.All(matrix, z => z.I > 0));
            Assert.IsTrue(ComplexMatrixHP.Any(matrix, z => z.I < 0));
            Assert.IsFalse(ComplexMatrixHP.Any(matrix, ComplexHP.IsZero));
            Assert.AreEqual(3L, ComplexMatrixHP.Count(matrix, z => z.I < 0));
        }
    }
}
