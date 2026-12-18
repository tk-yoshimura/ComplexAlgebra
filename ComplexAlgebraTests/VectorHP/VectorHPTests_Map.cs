using ComplexAlgebra;
using DoubleDoubleComplex;

namespace ComplexAlgebraTests {
    public partial class ComplexVectorHPTests {
        [TestMethod]
        public void FuncMapsUpToFourVectorsElementByElement() {
            ComplexVectorHP a = VectorHPTestCases.Components, b = VectorHPTestCases.Dense(4, 139);
            ComplexVectorHP c = VectorHPTestCases.Dense(4, 178), d = VectorHPTestCases.Dense(4, 189);
            Func<ComplexHP, ComplexHP> conjugate = ComplexHP.Conjugate;
            Func<ComplexHP, ComplexHP, ComplexHP> add = (x, y) => x + 2 * y;
            Func<ComplexHP, ComplexHP, ComplexHP, ComplexHP> addThree = (x, y, z) => x + 2 * y + 4 * z;
            Func<ComplexHP, ComplexHP, ComplexHP, ComplexHP, ComplexHP> addFour = (x, y, z, w) => x + 2 * y + 4 * z + 8 * w;
            ComplexVectorHP one = (conjugate, a), two = (add, (a, b)), three = (addThree, (a, b, c)), four = (addFour, (a, b, c, d));

            foreach ((int i, ComplexHP value) in a) {
                Assert.AreEqual(value.Conj, one[i]);
                Assert.AreEqual(value + 2 * b[i], two[i]);
                Assert.AreEqual(value + 2 * b[i] + 4 * c[i], three[i]);
                Assert.AreEqual(value + 2 * b[i] + 4 * c[i] + 8 * d[i], four[i]);
            }
        }

        [TestMethod]
        [DataRow(0)]
        [DataRow(1)]
        [DataRow(2)]
        [DataRow(3)]
        public void FuncRejectsAMismatchedDimensionInAnyArgument(int position) {
            ComplexVectorHP[] inputs = [VectorHPTestCases.Components, VectorHPTestCases.Components, VectorHPTestCases.Components, VectorHPTestCases.Components];
            inputs[position] = ComplexVectorHP.Zero(2);

            if (position < 2) {
                Assert.ThrowsExactly<ArgumentException>(() => ComplexVectorHP.Func((a, b) => a + b, inputs[0], inputs[1]));
            }
            if (position < 3) {
                Assert.ThrowsExactly<ArgumentException>(() => ComplexVectorHP.Func((a, b, c) => a + b + c, inputs[0], inputs[1], inputs[2]));
            }
            Assert.ThrowsExactly<ArgumentException>(() => ComplexVectorHP.Func((a, b, c, d) => a + b + c + d, inputs[0], inputs[1], inputs[2], inputs[3]));
        }

        [TestMethod]
        public void PredicatesSeeEveryComplexComponent() {
            ComplexVectorHP vector = VectorHPTestCases.Sequence;

            Assert.IsTrue(ComplexVectorHP.All(vector, z => z.R > 0));
            Assert.IsFalse(ComplexVectorHP.All(vector, z => z.I > 0));
            Assert.IsTrue(ComplexVectorHP.Any(vector, z => z.I < 0));
            Assert.IsFalse(ComplexVectorHP.Any(vector, ComplexHP.IsZero));
            Assert.AreEqual(3L, ComplexVectorHP.Count(vector, z => z.I < 0));
        }
    }
}
