using DoubleDouble;
using DoubleDoubleComplex;

namespace ComplexAlgebra {
    internal static class ComplexHPValue {
        internal static ComplexHP FromBlock(object value, string paramName) => value switch {
            ComplexHP z => z,
            Complex z => z,
            System.Numerics.Complex z => z,
            qdouble real => real,
            ddouble real => real,
            double real => real,
            float real => (double)real,
            int real => real,
            long real => real,
            string s => ComplexHP.Parse(s),
            _ => throw new ArgumentException($"unsupported type '{value?.GetType().Name ?? "null"}'", paramName)
        };
    }
}
