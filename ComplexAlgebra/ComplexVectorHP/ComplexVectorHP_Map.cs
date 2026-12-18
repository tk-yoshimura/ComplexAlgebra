using DoubleDoubleComplex;

namespace ComplexAlgebra {
    public partial class ComplexVectorHP {
        public static implicit operator ComplexVectorHP((Func<ComplexHP, ComplexHP> func, ComplexVectorHP arg) sel) {
            return Func(sel.func, sel.arg);
        }

        public static implicit operator ComplexVectorHP((Func<ComplexHP, ComplexHP, ComplexHP> func, (ComplexVectorHP vector1, ComplexVectorHP vector2) args) sel) {
            return Func(sel.func, sel.args.vector1, sel.args.vector2);
        }

        public static implicit operator ComplexVectorHP((Func<ComplexHP, ComplexHP, ComplexHP, ComplexHP> func, (ComplexVectorHP vector1, ComplexVectorHP vector2, ComplexVectorHP vector3) args) sel) {
            return Func(sel.func, sel.args.vector1, sel.args.vector2, sel.args.vector3);
        }

        public static implicit operator ComplexVectorHP((Func<ComplexHP, ComplexHP, ComplexHP, ComplexHP, ComplexHP> func, (ComplexVectorHP vector1, ComplexVectorHP vector2, ComplexVectorHP vector3, ComplexVectorHP vector4) args) sel) {
            return Func(sel.func, sel.args.vector1, sel.args.vector2, sel.args.vector3, sel.args.vector4);
        }

        public static ComplexVectorHP Func(Func<ComplexHP, ComplexHP> f, ComplexVectorHP vector) {
            ComplexHP[] x = vector.v, v = new ComplexHP[vector.Dim];

            for (int i = 0; i < v.Length; i++) {
                v[i] = f(x[i]);
            }

            return new ComplexVectorHP(v, cloning: false);
        }

        public static ComplexVectorHP Func(Func<ComplexHP, ComplexHP, ComplexHP> f, ComplexVectorHP vector1, ComplexVectorHP vector2) {
            if (vector1.Dim != vector2.Dim) {
                throw new ArgumentException("mismatch size", $"{nameof(vector1)},{nameof(vector2)}");
            }

            ComplexHP[] x = vector1.v, y = vector2.v, v = new ComplexHP[vector1.Dim];

            for (int i = 0; i < v.Length; i++) {
                v[i] = f(x[i], y[i]);
            }

            return new ComplexVectorHP(v, cloning: false);
        }

        public static ComplexVectorHP Func(Func<ComplexHP, ComplexHP, ComplexHP, ComplexHP> f, ComplexVectorHP vector1, ComplexVectorHP vector2, ComplexVectorHP vector3) {
            if (vector1.Dim != vector2.Dim || vector1.Dim != vector3.Dim) {
                throw new ArgumentException("mismatch size", $"{nameof(vector1)},{nameof(vector2)},{nameof(vector3)}");
            }

            ComplexHP[] x = vector1.v, y = vector2.v, z = vector3.v, v = new ComplexHP[vector1.Dim];

            for (int i = 0; i < v.Length; i++) {
                v[i] = f(x[i], y[i], z[i]);
            }

            return new ComplexVectorHP(v, cloning: false);
        }

        public static ComplexVectorHP Func(Func<ComplexHP, ComplexHP, ComplexHP, ComplexHP, ComplexHP> f, ComplexVectorHP vector1, ComplexVectorHP vector2, ComplexVectorHP vector3, ComplexVectorHP vector4) {
            if (vector1.Dim != vector2.Dim || vector1.Dim != vector3.Dim || vector1.Dim != vector4.Dim) {
                throw new ArgumentException("mismatch size", $"{nameof(vector1)},{nameof(vector2)},{nameof(vector3)},{nameof(vector4)}");
            }

            ComplexHP[] x = vector1.v, y = vector2.v, z = vector3.v, w = vector4.v, v = new ComplexHP[vector1.Dim];

            for (int i = 0; i < v.Length; i++) {
                v[i] = f(x[i], y[i], z[i], w[i]);
            }

            return new ComplexVectorHP(v, cloning: false);
        }
    }
}
