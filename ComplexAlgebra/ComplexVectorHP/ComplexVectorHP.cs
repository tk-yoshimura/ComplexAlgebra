using Algebra;
using DoubleDouble;
using DoubleDoubleComplex;
using System.Collections;
using System.Diagnostics;

namespace ComplexAlgebra {
    [DebuggerDisplay("{ToString(),nq}")]
    public partial class ComplexVectorHP :
        ICloneable, IFormattable,
        IEnumerable<(int index, ComplexHP val)>,
        System.Numerics.IAdditionOperators<ComplexVectorHP, ComplexVectorHP, ComplexVectorHP>,
        System.Numerics.ISubtractionOperators<ComplexVectorHP, ComplexVectorHP, ComplexVectorHP>,
        System.Numerics.IMultiplyOperators<ComplexVectorHP, ComplexVectorHP, ComplexVectorHP>,
        System.Numerics.IDivisionOperators<ComplexVectorHP, ComplexVectorHP, ComplexVectorHP>,
        System.Numerics.IUnaryPlusOperators<ComplexVectorHP, ComplexVectorHP>,
        System.Numerics.IUnaryNegationOperators<ComplexVectorHP, ComplexVectorHP> {

        internal readonly ComplexHP[] v;

        internal ComplexVectorHP(ComplexHP[] v, bool cloning) {
            this.v = cloning ? (ComplexHP[])v.Clone() : v;
        }

        protected ComplexVectorHP(int size) {
            this.v = new ComplexHP[size];

            for (int i = 0; i < v.Length; i++) {
                this.v[i] = ComplexHP.Zero;
            }
        }

        public ComplexVectorHP(params ComplexHP[] v) : this(v, cloning: true) { }

        public ComplexVectorHP(IEnumerable<ComplexHP> v) {
            this.v = v.ToArray();
        }

        public ComplexVectorHP(IReadOnlyCollection<ComplexHP> v) {
            this.v = [.. v];
        }

        public ComplexVectorHP(VectorHP real, VectorHP imag) {
            if (real.Dim != imag.Dim) {
                throw new ArgumentException("mismatch size", $"{nameof(real)}, {nameof(imag)}");
            }

            this.v = new ComplexHP[real.Dim];

            for (int i = 0; i < v.Length; i++) {
                this.v[i] = (real[i], imag[i]);
            }
        }

        public ComplexVectorHP(MatrixHP matrix) {
            if (matrix.Columns != 2) {
                throw new ArgumentException("invalid columns", nameof(matrix));
            }

            this.v = new ComplexHP[matrix.Rows];

            for (int i = 0; i < v.Length; i++) {
                this.v[i] = (matrix[i, 0], matrix[i, 1]);
            }
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public ComplexHP X {
            get => v[0];
            set => v[0] = value;
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public ComplexHP Y {
            get => v[1];
            set => v[1] = value;
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public ComplexHP Z {
            get => v[2];
            set => v[2] = value;
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public ComplexHP W {
            get => v[3];
            set => v[3] = value;
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public VectorHP R {
            get {
                return new(v.Select(c => c.R));
            }
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public VectorHP I {
            get {
                return new(v.Select(c => c.I));
            }
        }

        public int Dim => v.Length;

        public static implicit operator ComplexHP[](ComplexVectorHP vector) {
            return (ComplexHP[])vector.v.Clone();
        }

        public static implicit operator ComplexVectorHP(ComplexHP[] arr) {
            return new ComplexVectorHP(arr);
        }

        public static implicit operator ComplexVectorHP(Complex[] arr) =>
            new(Array.ConvertAll(arr, static value => (ComplexHP)value), cloning: false);

        public static implicit operator ComplexVectorHP(ComplexVector vector) => vector.v;

        public static explicit operator Complex[](ComplexVectorHP vector) =>
            Array.ConvertAll(vector.v, static value => (Complex)value);

        public static explicit operator ComplexVector(ComplexVectorHP vector) => (Complex[])vector;

        public static implicit operator ComplexVectorHP(Vector vector) => (VectorHP)vector;

        public static implicit operator ComplexVectorHP(VectorHP vector) {
            ComplexHP[] ret = new ComplexHP[vector.Dim];

            for (int i = 0; i < vector.Dim; i++) {
                ret[i] = vector[i];
            }

            return ret;
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public ComplexVectorHP Conj => Conjugate(this);

        public static ComplexVectorHP Conjugate(ComplexVectorHP v) {
            ComplexHP[] ret = new ComplexHP[v.Dim], e = v.v;

            for (int i = 0; i < ret.Length; i++) {
                ret[i] = e[i].Conj;
            }

            return new ComplexVectorHP(ret, cloning: false);
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public ComplexMatrixHP Horizontal {
            get {
                ComplexMatrixHP ret = ComplexMatrixHP.Zero(1, Dim);

                for (int i = 0; i < Dim; i++) {
                    ret.e[0, i] = v[i];
                }

                return ret;
            }
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public ComplexMatrixHP Vertical {
            get {
                ComplexMatrixHP ret = ComplexMatrixHP.Zero(Dim, 1);

                for (int i = 0; i < Dim; i++) {
                    ret.e[i, 0] = v[i];
                }

                return ret;
            }
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public ComplexVectorHP Normal {
            get {
                ComplexVectorHP scaled = IsFinite(this) && !IsZero(this) ? ScaleB(this, -MaxExponent) : this;
                return scaled / scaled.Norm;
            }
        }

        public static qdouble Distance(ComplexVectorHP vector1, ComplexVectorHP vector2) {
            return (vector1 - vector2).Norm;
        }

        public static qdouble SquareDistance(ComplexVectorHP vector1, ComplexVectorHP vector2) {
            return (vector1 - vector2).SquareNorm;
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public qdouble Norm =>
            IsFinite(this)
            ? (IsZero(this) ? qdouble.Zero : qdouble.Ldexp(qdouble.Sqrt(ScaleB(this, -MaxExponent).SquareNorm), MaxExponent))
            : !IsValid(this) ? qdouble.NaN : qdouble.PositiveInfinity;

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public qdouble SquareNorm {
            get {
                qdouble sum_sq = qdouble.Zero;

                foreach (var vi in v) {
                    sum_sq += vi.SquareNorm;
                }

                return sum_sq;
            }
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public ComplexHP Sum {
            get {
                ComplexHP sum = ComplexHP.Zero;

                for (int i = 0; i < Dim; i++) {
                    sum += v[i];
                }

                return sum;
            }
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public ComplexHP Mean => Sum / Dim;

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public int MaxExponent {
            get {
                int max_exponent = int.MinValue + 1; // abs(int.minvalue) throw arithmetic exception

                for (int i = 0; i < Dim; i++) {
                    max_exponent = int.Max(ComplexHP.ILogB(v[i]), max_exponent);
                }

                return max_exponent;
            }
        }

        public static ComplexVectorHP ScaleB(ComplexVectorHP vector, int n) {
            ComplexVectorHP ret = vector.Copy();

            for (int i = 0; i < ret.Dim; i++) {
                ret.v[i] = ComplexHP.Ldexp(ret.v[i], n);
            }

            return ret;
        }

        public static ComplexVectorHP Zero(int size) {
            return new ComplexVectorHP(size);
        }

        public static ComplexVectorHP Fill(int size, ComplexHP value) {
            ComplexHP[] v = new ComplexHP[size];

            for (int i = 0; i < v.Length; i++) {
                v[i] = value;
            }

            return new ComplexVectorHP(v, cloning: false);
        }

        public static ComplexVectorHP Fill(int size, qdouble value) {
            return Fill(size, (ComplexHP)value);
        }

        public static ComplexVectorHP Invalid(int size) {
            return Fill(size, value: qdouble.NaN);
        }

        public static bool IsZero(ComplexVectorHP vector) {
            for (int i = 0; i < vector.Dim; i++) {
                if (!ComplexHP.IsZero(vector.v[i])) {
                    return false;
                }
            }

            return true;
        }

        public static bool IsFinite(ComplexVectorHP vector) {
            for (int i = 0; i < vector.Dim; i++) {
                if (!ComplexHP.IsFinite(vector.v[i])) {
                    return false;
                }
            }

            return true;
        }

        public static bool IsInfinity(ComplexVectorHP vector) {
            if (!IsValid(vector)) {
                return false;
            }

            for (int i = 0; i < vector.Dim; i++) {
                if (qdouble.IsInfinity(vector.v[i].R)) {
                    return true;
                }
                if (qdouble.IsInfinity(vector.v[i].I)) {
                    return true;
                }
            }

            return false;
        }

        public static bool IsValid(ComplexVectorHP vector) {
            if (vector.Dim < 1) {
                return false;
            }

            for (int i = 0; i < vector.Dim; i++) {
                if (qdouble.IsNaN(vector.v[i].R)) {
                    return false;
                }
                if (qdouble.IsNaN(vector.v[i].I)) {
                    return false;
                }
            }

            return true;
        }

        public override bool Equals(object obj) {
            return (obj is not null) && obj is ComplexVectorHP vector && vector == this;
        }

        public override int GetHashCode() {
            return Dim > 0 ? v[0]?.GetHashCode() ?? 0 : 0;
        }

        public object Clone() {
            return new ComplexVectorHP(v);
        }

        public ComplexVectorHP Copy() {
            return new ComplexVectorHP(v);
        }

        public IEnumerator<(int index, ComplexHP val)> GetEnumerator() {
            for (int i = 0; i < Dim; i++) {
                yield return (i, v[i]);
            }
        }

        IEnumerator IEnumerable.GetEnumerator() => GetEnumerator();
    }
}
