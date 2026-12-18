using DoubleDouble;
using DoubleDoubleComplex;

namespace ComplexAlgebra {
    public partial class ComplexVectorHP {
        public static ComplexVectorHP operator +(ComplexVectorHP vector) {
            return (ComplexVectorHP)vector.Clone();
        }

        public static ComplexVectorHP operator -(ComplexVectorHP vector) {
            ComplexHP[] ret = new ComplexHP[vector.Dim], v = vector.v;

            for (int i = 0; i < ret.Length; i++) {
                ret[i] = -v[i];
            }

            return new ComplexVectorHP(ret, cloning: false);
        }

        public static ComplexVectorHP operator +(ComplexVectorHP vector1, ComplexVectorHP vector2) {
            if (vector1.Dim != vector2.Dim) {
                throw new ArgumentException("mismatch size", $"{nameof(vector1)},{nameof(vector2)}");
            }

            ComplexHP[] ret = new ComplexHP[vector1.Dim], v1 = vector1.v, v2 = vector2.v;

            for (int i = 0; i < ret.Length; i++) {
                ret[i] = v1[i] + v2[i];
            }

            return new ComplexVectorHP(ret, cloning: false);
        }

        public static ComplexVectorHP operator -(ComplexVectorHP vector1, ComplexVectorHP vector2) {
            if (vector1.Dim != vector2.Dim) {
                throw new ArgumentException("mismatch size", $"{nameof(vector1)},{nameof(vector2)}");
            }

            ComplexHP[] ret = new ComplexHP[vector1.Dim], v1 = vector1.v, v2 = vector2.v;

            for (int i = 0; i < ret.Length; i++) {
                ret[i] = v1[i] - v2[i];
            }

            return new ComplexVectorHP(ret, cloning: false);
        }

        public static ComplexVectorHP operator *(ComplexVectorHP vector1, ComplexVectorHP vector2) {
            if (vector1.Dim != vector2.Dim) {
                throw new ArgumentException("mismatch size", $"{nameof(vector1)},{nameof(vector2)}");
            }

            ComplexHP[] ret = new ComplexHP[vector1.Dim], v1 = vector1.v, v2 = vector2.v;

            for (int i = 0; i < ret.Length; i++) {
                ret[i] = v1[i] * v2[i];
            }

            return new ComplexVectorHP(ret, cloning: false);
        }

        public static ComplexVectorHP operator /(ComplexVectorHP vector1, ComplexVectorHP vector2) {
            if (vector1.Dim != vector2.Dim) {
                throw new ArgumentException("mismatch size", $"{nameof(vector1)},{nameof(vector2)}");
            }

            ComplexHP[] ret = new ComplexHP[vector1.Dim], v1 = vector1.v, v2 = vector2.v;

            for (int i = 0; i < ret.Length; i++) {
                ret[i] = v1[i] / v2[i];
            }

            return new ComplexVectorHP(ret, cloning: false);
        }

        public static ComplexVectorHP operator +(qdouble r, ComplexVectorHP vector) {
            ComplexHP[] ret = new ComplexHP[vector.Dim], v = vector.v;

            for (int i = 0; i < ret.Length; i++) {
                ret[i] = r + v[i];
            }

            return new ComplexVectorHP(ret, cloning: false);
        }

        public static ComplexVectorHP operator +(ComplexHP r, ComplexVectorHP vector) {
            ComplexHP[] ret = new ComplexHP[vector.Dim], v = vector.v;

            for (int i = 0; i < ret.Length; i++) {
                ret[i] = r + v[i];
            }

            return new ComplexVectorHP(ret, cloning: false);
        }

        public static ComplexVectorHP operator +(ComplexVectorHP vector, qdouble r) {
            return r + vector;
        }

        public static ComplexVectorHP operator +(ComplexVectorHP vector, ComplexHP r) {
            return r + vector;
        }

        public static ComplexVectorHP operator -(qdouble r, ComplexVectorHP vector) {
            ComplexHP[] ret = new ComplexHP[vector.Dim], v = vector.v;

            for (int i = 0; i < ret.Length; i++) {
                ret[i] = r - v[i];
            }

            return new ComplexVectorHP(ret, cloning: false);
        }

        public static ComplexVectorHP operator -(ComplexHP r, ComplexVectorHP vector) {
            ComplexHP[] ret = new ComplexHP[vector.Dim], v = vector.v;

            for (int i = 0; i < ret.Length; i++) {
                ret[i] = r - v[i];
            }

            return new ComplexVectorHP(ret, cloning: false);
        }

        public static ComplexVectorHP operator -(ComplexVectorHP vector, qdouble r) {
            return (-r) + vector;
        }

        public static ComplexVectorHP operator -(ComplexVectorHP vector, ComplexHP r) {
            return (-r) + vector;
        }

        public static ComplexVectorHP operator *(qdouble r, ComplexVectorHP vector) {
            ComplexHP[] ret = new ComplexHP[vector.Dim], v = vector.v;

            for (int i = 0; i < ret.Length; i++) {
                ret[i] = r * v[i];
            }

            return new ComplexVectorHP(ret, cloning: false);
        }

        public static ComplexVectorHP operator *(ComplexHP r, ComplexVectorHP vector) {
            ComplexHP[] ret = new ComplexHP[vector.Dim], v = vector.v;

            for (int i = 0; i < ret.Length; i++) {
                ret[i] = r * v[i];
            }

            return new ComplexVectorHP(ret, cloning: false);
        }

        public static ComplexVectorHP operator *(ComplexVectorHP vector, qdouble r) {
            return r * vector;
        }

        public static ComplexVectorHP operator *(ComplexVectorHP vector, ComplexHP r) {
            return r * vector;
        }

        public static ComplexVectorHP operator /(qdouble r, ComplexVectorHP vector) {
            ComplexHP[] ret = new ComplexHP[vector.Dim], v = vector.v;

            for (int i = 0; i < ret.Length; i++) {
                ret[i] = r / v[i];
            }

            return new ComplexVectorHP(ret, cloning: false);
        }

        public static ComplexVectorHP operator /(ComplexHP r, ComplexVectorHP vector) {
            ComplexHP[] ret = new ComplexHP[vector.Dim], v = vector.v;

            for (int i = 0; i < ret.Length; i++) {
                ret[i] = r / v[i];
            }

            return new ComplexVectorHP(ret, cloning: false);
        }

        public static ComplexVectorHP operator /(ComplexVectorHP vector, qdouble r) {
            return Func(value => value / r, vector);
        }

        public static ComplexVectorHP operator /(ComplexVectorHP vector, ComplexHP r) {
            return Func(value => value / r, vector);
        }

        public static ComplexHP Dot(ComplexVectorHP vector1, ComplexVectorHP vector2) {
            if (vector1.Dim != vector2.Dim) {
                throw new ArgumentException("mismatch size", $"{nameof(vector1)},{nameof(vector2)}");
            }

            ComplexHP sum = ComplexHP.Zero;

            for (int i = 0, dim = vector1.Dim; i < dim; i++) {
                sum += vector1.v[i] * vector2.v[i].Conj;
            }

            return sum;
        }

        public static ComplexHP Polynomial(ComplexHP x, ComplexVectorHP coef) {
            if (coef.Dim < 1) {
                return ComplexHP.Zero;
            }

            ComplexHP y = coef[^1];

            for (int i = coef.Dim - 2; i >= 0; i--) {
                y = coef[i] + x * y;
            }

            return y;
        }

        public static ComplexVectorHP Polynomial(ComplexVectorHP x, ComplexVectorHP coef) {
            if (coef.Dim < 1) {
                return Zero(x.Dim);
            }

            ComplexVectorHP y = Fill(x.Dim, coef[^1]);

            for (int i = coef.Dim - 2; i >= 0; i--) {
                ComplexHP c = coef[i];

                for (int j = 0, n = x.Dim; j < n; j++) {
                    y[j] = c + x[j] * y[j];
                }
            }

            return y;
        }

        public static bool operator ==(ComplexVectorHP vector1, ComplexVectorHP vector2) {
            if (ReferenceEquals(vector1, vector2)) {
                return true;
            }
            if (vector1 is null || vector2 is null) {
                return false;
            }

            return vector1.v.AsSpan().SequenceEqual(vector2.v);
        }

        public static bool operator !=(ComplexVectorHP vector1, ComplexVectorHP vector2) {
            return !(vector1 == vector2);
        }
    }
}
