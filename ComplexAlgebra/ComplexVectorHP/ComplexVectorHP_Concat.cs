using Algebra;
using DoubleDouble;
using DoubleDoubleComplex;

namespace ComplexAlgebra {
    public partial class ComplexVectorHP {
        public static ComplexVectorHP Concat(params object[] blocks) {
            List<ComplexHP> v = [];

            foreach (object obj in blocks) {
                if (obj is ComplexVectorHP cvector) {
                    v.AddRange(cvector.v);
                }
                else if (obj is VectorHP real) {
                    v.AddRange(real.Select(item => (ComplexHP)item.val));
                }
                else if (obj is ComplexVector standard) {
                    v.AddRange(standard.v.Select(value => (ComplexHP)value));
                }
                else if (obj is Vector standard_real) {
                    v.AddRange(standard_real.Select(item => (ComplexHP)(qdouble)item.val));
                }
                else {
                    v.Add(ComplexHPValue.FromBlock(obj, nameof(blocks)));
                }
            }

            return new ComplexVectorHP(v);
        }

        public static ComplexVectorHP Concat(params ComplexVectorHP[] blocks) {
            List<ComplexHP> v = [];

            foreach (ComplexVectorHP vector in blocks) {
                v.AddRange(vector.v);
            }

            return new ComplexVectorHP(v);
        }
    }
}
