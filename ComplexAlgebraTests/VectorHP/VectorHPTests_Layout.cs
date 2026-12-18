using Algebra;
using ComplexAlgebra;
using DoubleDouble;
using DoubleDoubleComplex;

namespace ComplexAlgebraTests {
    public partial class ComplexVectorHPTests {
        [TestMethod]
        public void RangeGettersReadFromEitherEndAndReturnCopies() {
            ComplexVectorHP vector = VectorHPTestCases.Sequence;
            ComplexVectorHP slice = vector[1..^1];

            Assert.AreEqual(new ComplexVectorHP((2, -2), (3, 3), (4, -4), (5, 5)), slice);
            Assert.AreEqual(vector[5], vector[^1]);
            Assert.AreEqual(0, vector[2..2].Dim);
            slice[0] = 0;
            Assert.AreEqual((ComplexHP)(2, -2), vector[1]);
        }

        [TestMethod]
        public void RangeAndFromEndSettersChangeOnlySelectedElements() {
            ComplexVectorHP vector = VectorHPTestCases.Sequence;
            ComplexVectorHP replacement = new ComplexHP[] { qdouble.Pi, (0, qdouble.E) };
            vector[^3..^1] = replacement;
            vector[^1] = -2;

            Assert.AreEqual(new ComplexVectorHP((1, 1), (2, -2), (3, 3), qdouble.Pi, (0, qdouble.E), -2), vector);
            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => vector[1..4] = replacement);
            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => _ = vector[1..^8]);
        }

        [TestMethod]
        public void IndexListsPreserveOrderingAndAllowRepeatedPositions() {
            ComplexVectorHP vector = VectorHPTestCases.Sequence;
            int[] indexes = [4, 0, 4, 2];

            Assert.AreEqual(new ComplexVectorHP((5, 5), (1, 1), (5, 5), (3, 3)), vector[indexes]);
            vector[indexes] = new ComplexVectorHP(11, 12, qdouble.E, 14);

            Assert.AreEqual(new ComplexVectorHP(12, (2, -2), 14, (4, -4), qdouble.E, (6, -6)), vector);
            Assert.ThrowsExactly<ArgumentException>(() => vector[indexes] = VectorHPTestCases.Sequence);
        }

        [TestMethod]
        public void EnumerableIndexesWorkForReadingAndWriting() {
            ComplexVectorHP vector = VectorHPTestCases.Sequence;
            IEnumerable<int> indexes = Enumerable.Range(1, 2).Reverse();

            Assert.AreEqual(new ComplexVectorHP((ComplexHP)(3, 3), (2, -2)), vector[indexes]);
            vector[indexes] = new ComplexVectorHP(qdouble.Pi, qdouble.E);

            Assert.AreEqual((ComplexHP)qdouble.E, vector[1]);
            Assert.AreEqual((ComplexHP)qdouble.Pi, vector[2]);
        }

        [TestMethod]
        public void ConcatPreservesTypedVectorOrder() {
            ComplexVectorHP a = VectorHPTestCases.Components, b = VectorHPTestCases.Sequence;
            ComplexHP[] expected = [.. (ComplexHP[])a, .. (ComplexHP[])b, .. (ComplexHP[])a];

            Assert.AreEqual(new ComplexVectorHP(expected), ComplexVectorHP.Concat(a, ComplexVectorHP.Zero(0), b, a));
            Assert.AreEqual(0, ComplexVectorHP.Concat(Array.Empty<ComplexVectorHP>()).Dim);
        }

        [TestMethod]
        public void MixedConcatSupportsRealComplexAndScalarInputs() {
            ComplexVectorHP vector = VectorHPTestCases.Components;
            VectorHP realHP = new qdouble[] { qdouble.E, 6 };
            Vector real = new(7, 8);
            ComplexVector standard = new(9, 10);
            ComplexVectorHP actual = ComplexVectorHP.Concat(
                vector, realHP, real, standard, (Complex)(2, 3), new System.Numerics.Complex(-2, 3),
                (ddouble)11, 12d, 13f, 14, long.MaxValue, "-15+1e-39i");
            ComplexHP[] expected = [
                .. (ComplexHP[])vector, qdouble.E, 6, 7, 8, 9, 10, (2, 3), (-2, 3),
                11, 12, 13, 14, (qdouble)(ddouble)long.MaxValue, (-15, qdouble.Parse("1e-39"))
            ];

            Assert.AreEqual(new ComplexVectorHP(expected), actual);
            Assert.ThrowsExactly<ArgumentException>(() => ComplexVectorHP.Concat(vector, true));
        }

        [TestMethod]
        public void TwoAxisMeshVariesTheFirstAxisFastest() {
            ComplexVectorHP x = VectorHPTestCases.Components[..2], y = VectorHPTestCases.Sequence[..3];
            var expected = (from wy in y from wx in x select (wx.val, wy.val)).ToArray();
            var (actualX, actualY) = ComplexVectorHP.MeshGrid(x, y);

            CollectionAssert.AreEqual(expected.Select(p => p.Item1).ToArray(), (ComplexHP[])actualX);
            CollectionAssert.AreEqual(expected.Select(p => p.Item2).ToArray(), (ComplexHP[])actualY);
        }

        [TestMethod]
        public void ThreeAxisMeshProducesCartesianProduct() {
            ComplexVectorHP x = VectorHPTestCases.Components[..2], y = VectorHPTestCases.Sequence[..3], z = new(7, 8);
            var expected = (from wz in z from wy in y from wx in x select (wx.val, wy.val, wz.val)).ToArray();
            var (actualX, actualY, actualZ) = ComplexVectorHP.MeshGrid(x, y, z);

            CollectionAssert.AreEqual(expected.Select(p => p.Item1).ToArray(), (ComplexHP[])actualX);
            CollectionAssert.AreEqual(expected.Select(p => p.Item2).ToArray(), (ComplexHP[])actualY);
            CollectionAssert.AreEqual(expected.Select(p => p.Item3).ToArray(), (ComplexHP[])actualZ);
        }

        [TestMethod]
        public void FourAxisMeshProducesCartesianProduct() {
            ComplexVectorHP x = VectorHPTestCases.Components[..2], y = VectorHPTestCases.Sequence[..3], z = new(7, 8), w = new(9, 10);
            var expected = (from ww in w from wz in z from wy in y from wx in x select (wx.val, wy.val, wz.val, ww.val)).ToArray();
            var (actualX, actualY, actualZ, actualW) = ComplexVectorHP.MeshGrid(x, y, z, w);

            CollectionAssert.AreEqual(expected.Select(p => p.Item1).ToArray(), (ComplexHP[])actualX);
            CollectionAssert.AreEqual(expected.Select(p => p.Item2).ToArray(), (ComplexHP[])actualY);
            CollectionAssert.AreEqual(expected.Select(p => p.Item3).ToArray(), (ComplexHP[])actualZ);
            CollectionAssert.AreEqual(expected.Select(p => p.Item4).ToArray(), (ComplexHP[])actualW);
        }
    }
}
