using DoubleDouble;
using DoubleDoubleComplex;

namespace ComplexAlgebra {
    public partial class ComplexMatrixHP {
        public static ComplexMatrixHP Cholesky(ComplexMatrixHP m, bool enable_check_hermitian = true) {
            if (!IsSquare(m)) {
                throw new ArgumentException("not square matrix", nameof(m));
            }

            int n = m.Size;

            if ((enable_check_hermitian && !IsHermitian(m)) || !IsFinite(m)) {
                return Invalid(n);
            }

            if (IsZero(m)) {
                return Zero(n);
            }

            int exponent = (m.MaxExponent / 2) * 2;

            ComplexMatrixHP u = ScaleB(m, -exponent);

            ComplexHP[,] v = new ComplexHP[n, n];

            for (int i = 0; i < n; i++) {
                for (int j = 0; j < i; j++) {
                    ComplexHP v_ij = u[i, j];
                    for (int k = 0; k < j; k++) {
                        v_ij -= v[i, k] * v[j, k].Conj;
                    }
                    v[i, j] = v_ij / v[j, j];
                }

                qdouble v_ii = u[i, i].R;
                for (int k = 0; k < i; k++) {
                    v_ii -= v[i, k].SquareNorm;
                }
                if (v_ii <= 0d) {
                    return Invalid(n);
                }
                v[i, i] = qdouble.Sqrt(v_ii);

                for (int j = i + 1; j < n; j++) {
                    v[i, j] = ComplexHP.Zero;
                }
            }

            ComplexMatrixHP l = ScaleB(new ComplexMatrixHP(v, cloning: false), exponent / 2);

            return l;
        }

        public static ComplexMatrixHP InversePositiveHermitian(ComplexMatrixHP m, bool enable_check_hermitian = true) {
            if (!IsSquare(m)) {
                throw new ArgumentException("not square matrix", nameof(m));
            }

            int n = m.Size;

            if (!IsFinite(m)) {
                return Invalid(n, n);
            }

            ComplexMatrixHP l = Cholesky(m, enable_check_hermitian);

            if (!IsFinite(l) || IsZero(l)) {
                return Invalid(n);
            }

            ComplexMatrixHP v = Identity(n);

            for (int i = 0; i < n; i++) {
                ComplexHP inv_mii = 1d / l.e[i, i];
                for (int j = 0; j < n; j++) {
                    v.e[i, j] *= inv_mii;
                }

                for (int j = i + 1; j < n; j++) {
                    ComplexHP mul = l.e[j, i];
                    for (int k = 0; k < n; k++) {
                        v.e[j, k] -= v.e[i, k] * mul;
                    }
                }
            }

            ComplexHP[,] ret = new ComplexHP[n, n];
            v = v.T;

            for (int i = 0; i < n; i++) {
                for (int j = 0; j <= i; j++) {
                    ComplexHP s = ComplexHP.Zero;

                    for (int k = i; k < n; k++) {
                        s += v.e[i, k].Conj * v.e[j, k];
                    }

                    if (i != j) {
                        ret[i, j] = s;
                        ret[j, i] = s.Conj;
                    }
                    else {
                        ret[i, i] = s.R;
                    }
                }
            }

            ComplexMatrixHP w = new(ret, cloning: false);

            return w;
        }

        public static ComplexVectorHP SolvePositiveHermitian(ComplexMatrixHP m, ComplexVectorHP v, bool enable_check_hermitian = true) {
            if (!IsSquare(m) || m.Size != v.Dim) {
                throw new ArgumentException("invalid size", $"{nameof(m)}, {nameof(v)}");
            }

            int n = m.Size;

            if (!IsFinite(m)) {
                return ComplexVectorHP.Invalid(n);
            }

            ComplexMatrixHP l = Cholesky(m, enable_check_hermitian);

            if (!IsFinite(l) || IsZero(l)) {
                return ComplexVectorHP.Invalid(n);
            }

            v = v.Copy();

            for (int i = 0; i < n; i++) {
                ComplexHP inv_mii = 1d / l.e[i, i];
                v[i] *= inv_mii;

                for (int j = i + 1; j < n; j++) {
                    ComplexHP mul = l.e[j, i];
                    v[j] -= v[i] * mul;
                }
            }

            for (int i = n - 1; i >= 0; i--) {
                ComplexHP inv_mii = 1d / l.e[i, i].Conj;
                v[i] *= inv_mii;

                for (int j = i - 1; j >= 0; j--) {
                    ComplexHP mul = l.e[i, j].Conj;
                    v[j] -= v[i] * mul;
                }
            }

            return v;
        }
    }
}
