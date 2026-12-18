using Algebra;
using ComplexAlgebra;
using DoubleDouble;
using DoubleDoubleComplex;
using System.Globalization;
using static ComplexAlgebraTests.HighPrecisionTestCase;

namespace ComplexAlgebraTests {
    [TestClass]
    public partial class ComplexVectorHPTests {
        [TestMethod]
        public void CreateFromArraySequenceAndRealImaginaryParts() {
            ComplexVectorHP expected = VectorHPTestCases.Components;
            ComplexHP[] values = expected;
            VectorHP real = new qdouble[] { qdouble.Pi, -1, 3, 0 };
            VectorHP imaginary = new qdouble[] { 2, qdouble.E, -4, 5 };

            Assert.AreEqual(expected, new ComplexVectorHP(values));
            Assert.AreEqual(expected, new ComplexVectorHP(values.Where(_ => true)));
            Assert.AreEqual(expected, new ComplexVectorHP((IReadOnlyCollection<ComplexHP>)values));
            Assert.AreEqual(expected, new ComplexVectorHP(real, imaginary));
            Assert.AreEqual(expected, new ComplexVectorHP(MatrixHP.HConcat(real, imaginary)));
            Assert.AreEqual(real, expected.R);
            Assert.AreEqual(imaginary, expected.I);
            Assert.ThrowsExactly<ArgumentException>(() => new ComplexVectorHP(real, VectorHP.Zero(3)));
            Assert.ThrowsExactly<ArgumentException>(() => new ComplexVectorHP(MatrixHP.Zero(3, 1)));
        }

        [TestMethod]
        public void CopyCloneAndArrayConversionsHaveIndependentStorage() {
            ComplexHP[] source = VectorHPTestCases.Components;
            ComplexVectorHP vector = source;
            ComplexVectorHP copy = vector.Copy(), clone = (ComplexVectorHP)vector.Clone();
            ComplexHP[] exported = vector;

            Assert.IsTrue(vector == copy);
            Assert.AreEqual(vector.GetHashCode(), copy.GetHashCode());
            source[0] = copy[1] = clone[2] = exported[3] = 9;

            Assert.AreEqual(VectorHPTestCases.Components, vector);
            Assert.IsTrue(vector != copy);
            Assert.AreNotEqual(vector, clone);
        }

        [TestMethod]
        public void ConversionsBetweenPrecisionsPreserveTheRepresentableComponents() {
            ComplexVector standard = new((1, -2), (2, -3), (3, -4));
            ComplexVectorHP widened = standard;
            VectorHP real = new qdouble[] { qdouble.Pi, qdouble.E };
            ComplexVectorHP fromReal = real;

            Assert.AreEqual(standard, (ComplexVector)widened);
            Assert.AreEqual(real, fromReal.R);
            Assert.IsTrue(VectorHP.IsZero(fromReal.I));
            Assert.AreNotEqual(qdouble.Pi, (qdouble)((ComplexVector)fromReal)[0].R);
        }

        [TestMethod]
        public void CoordinatePropertiesAndEnumerationUseVectorOrder() {
            ComplexVectorHP vector = VectorHPTestCases.Components;

            Assert.AreEqual((vector[0], vector[1], vector[2], vector[3]), (vector.X, vector.Y, vector.Z, vector.W));
            vector.X = 1;
            vector.Y = 2;
            vector.Z = 3;
            vector.W = 4;

            CollectionAssert.AreEqual(new[] { (0, (ComplexHP)1), (1, (ComplexHP)2), (2, (ComplexHP)3), (3, (ComplexHP)4) }, vector.ToArray());
        }

        [TestMethod]
        public void ConjugationAndRowColumnConversionsPreserveBothComponents() {
            ComplexVectorHP vector = VectorHPTestCases.Components;
            ComplexVectorHP conjugate = new ComplexHP[] { (qdouble.Pi, -2), (-1, -qdouble.E), (3, 4), (0, -5) };

            Assert.AreEqual(conjugate, vector.Conj);
            Assert.AreEqual(vector, conjugate.Conj);
            Assert.AreEqual((1, 4), vector.Horizontal.Shape);
            Assert.AreEqual((4, 1), vector.Vertical.Shape);
            Assert.AreEqual(vector, vector.Horizontal[0, ..]);
            Assert.AreEqual(vector, vector.Vertical[.., 0]);
        }

        [TestMethod]
        public void TupleConversionsSupportEveryArityAndRejectMismatches() {
            ComplexHP a = (qdouble.Pi, 2), b = (-1, qdouble.E), c = 3, d = 4, e = 5, f = 6, g = 7, h = 8;
            ComplexVectorHP v2 = (a, b), v3 = (a, b, c), v4 = (a, b, c, d), v5 = (a, b, c, d, e);
            ComplexVectorHP v6 = (a, b, c, d, e, f), v7 = (a, b, c, d, e, f, g), v8 = (a, b, c, d, e, f, g, h);

            (ComplexHP x2, ComplexHP y2) = v2;
            (ComplexHP x3, ComplexHP y3, ComplexHP z3) = v3;
            (ComplexHP x4, ComplexHP y4, ComplexHP z4, ComplexHP w4) = v4;
            v5.Deconstruct(out var a5, out var b5, out var c5, out var d5, out var e5);
            v6.Deconstruct(out var a6, out var b6, out var c6, out var d6, out var e6, out var f6);
            v7.Deconstruct(out var a7, out var b7, out var c7, out var d7, out var e7, out var f7, out var g7);
            v8.Deconstruct(out var a8, out var b8, out var c8, out var d8, out var e8, out var f8, out var g8, out var h8);

            Assert.AreEqual((a, b), (x2, y2));
            Assert.AreEqual((a, b, c), (x3, y3, z3));
            Assert.AreEqual((a, b, c, d), (x4, y4, z4, w4));
            Assert.AreEqual((a, b, c, d, e), (a5, b5, c5, d5, e5));
            Assert.AreEqual((a, b, c, d, e, f), (a6, b6, c6, d6, e6, f6));
            Assert.AreEqual((a, b, c, d, e, f, g), (a7, b7, c7, d7, e7, f7, g7));
            Assert.AreEqual((a, b, c, d, e, f, g, h), (a8, b8, c8, d8, e8, f8, g8, h8));
            Assert.ThrowsExactly<InvalidOperationException>(() => v2.Deconstruct(out _, out _, out _));
            Assert.ThrowsExactly<InvalidOperationException>(() => v8.Deconstruct(out _, out _));
        }

        [TestMethod]
        [DataRow(-600)]
        [DataRow(0)]
        [DataRow(600)]
        public void NormAndNormalizationUseScaling(int exponent) {
            ComplexVectorHP vector = new ComplexHP[] { (3, 4), (0, 12) };
            ComplexVectorHP scaled = ComplexVectorHP.ScaleB(vector, exponent);

            AssertNear(qdouble.Abs(qdouble.Ldexp(scaled.Norm, -exponent) / 13 - 1));
            AssertNear(qdouble.Abs(scaled.Normal.Norm - 1));
            AssertNear(vector.Normal, scaled.Normal);
            Assert.AreEqual(vector, ComplexVectorHP.ScaleB(scaled, -exponent));
        }

        [TestMethod]
        public void ValidityPredicatesDistinguishZerosInfinitiesAndNaNs() {
            ComplexVectorHP zero = ComplexVectorHP.Zero(4);
            ComplexVectorHP infinity = new ComplexHP[] { (1, qdouble.PositiveInfinity), 2 };
            ComplexVectorHP invalid = ComplexVectorHP.Invalid(2);

            Assert.IsTrue(ComplexVectorHP.IsZero(zero));
            Assert.IsTrue(ComplexVectorHP.IsFinite(zero));
            Assert.IsTrue(ComplexVectorHP.IsValid(infinity));
            Assert.IsTrue(ComplexVectorHP.IsInfinity(infinity));
            Assert.IsFalse(ComplexVectorHP.IsFinite(infinity));
            Assert.IsTrue(qdouble.IsPositiveInfinity(infinity.Norm));
            Assert.IsFalse(ComplexVectorHP.IsValid(invalid));
            Assert.IsFalse(ComplexVectorHP.IsInfinity(invalid));
            Assert.IsTrue(qdouble.IsNaN(invalid.Norm));
            Assert.IsFalse(ComplexVectorHP.IsValid(ComplexVectorHP.Zero(0)));
        }

        [TestMethod]
        public void FormatUsesTheHighPrecisionComponents() {
            ComplexVectorHP vector = VectorHPTestCases.Components;
            string expected = string.Join(", ", vector.Select(item => item.val.ToString("e20", CultureInfo.InvariantCulture)));

            Assert.AreEqual($"[ {expected} ]", vector.ToString("e20", CultureInfo.InvariantCulture));
            Assert.AreEqual("invalid", ComplexVectorHP.Invalid(2).ToString());
        }
    }
}
