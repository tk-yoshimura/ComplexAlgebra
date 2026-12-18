using ComplexAlgebra;
using DoubleDouble;
using DoubleDoubleComplex;

namespace ComplexAlgebraTests {
    internal static class VectorHPTestCases {
        internal static ComplexVectorHP Components => new ComplexHP[] {
            (qdouble.Pi, 2), (-1, qdouble.E), (3, -4), (0, 5)
        };

        internal static ComplexVectorHP Sequence => new ComplexHP[] {
            (1, 1), (2, -2), (3, 3), (4, -4), (5, 5), (6, -6)
        };

        internal static ComplexVectorHP Dense(int dimension, int seed) {
            Random random = new(seed);
            return new ComplexVectorHP(Enumerable.Range(0, dimension).Select(_ => HighPrecisionTestCase.NextComplex(random)));
        }
    }
}
