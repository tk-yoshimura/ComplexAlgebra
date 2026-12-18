using ComplexAlgebra;
using DoubleDouble;
using DoubleDoubleComplex;

namespace ComplexAlgebraTests {
    internal static class HighPrecisionTestCase {
        internal static ComplexHP NextComplex(Random random) => (NextScalar(random), NextScalar(random));

        private static qdouble NextScalar(Random random) =>
            random.Next(-7, 8) + qdouble.Ldexp(qdouble.Pi * random.Next(1, 32), -115);

        internal static void AssertNear(qdouble residual, double tolerance = 1e-58, string? operation = null) {
            Assert.IsTrue(residual <= tolerance, $"{operation ?? "Residual"}: {residual}, limit: {tolerance}.");
        }

        internal static void AssertNear(ComplexMatrixHP expected, ComplexMatrixHP actual, double tolerance = 1e-58, string? operation = null) {
            Assert.AreEqual(expected.Shape, actual.Shape);
            AssertNear((expected - actual).Norm / qdouble.Max(qdouble.One, expected.Norm), tolerance, operation);
        }

        internal static void AssertNear(ComplexVectorHP expected, ComplexVectorHP actual, double tolerance = 1e-58, string? operation = null) {
            Assert.AreEqual(expected.Dim, actual.Dim);
            AssertNear((expected - actual).Norm / qdouble.Max(qdouble.One, expected.Norm), tolerance, operation);
        }
    }
}
