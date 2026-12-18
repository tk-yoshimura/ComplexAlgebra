using Algebra;
using DoubleDouble;
using DoubleDoubleComplex;
using System.Collections;
using System.Diagnostics;

namespace ComplexAlgebra {
    [DebuggerDisplay("{ToString(),nq}")]
    public partial class ComplexMatrixHP :
        ICloneable, IFormattable,
        IEnumerable<(int row_index, int column_index, ComplexHP val)>,
        System.Numerics.IAdditionOperators<ComplexMatrixHP, ComplexMatrixHP, ComplexMatrixHP>,
        System.Numerics.ISubtractionOperators<ComplexMatrixHP, ComplexMatrixHP, ComplexMatrixHP>,
        System.Numerics.IMultiplyOperators<ComplexMatrixHP, ComplexMatrixHP, ComplexMatrixHP>,
        System.Numerics.IUnaryPlusOperators<ComplexMatrixHP, ComplexMatrixHP>,
        System.Numerics.IUnaryNegationOperators<ComplexMatrixHP, ComplexMatrixHP> {

        internal readonly ComplexHP[,] e;

        protected ComplexMatrixHP(ComplexHP[,] m, bool cloning) {
            this.e = cloning ? (ComplexHP[,])m.Clone() : m;
        }

        protected ComplexMatrixHP(int rows, int columns) {
            if (rows <= 0 || columns <= 0) {
                throw new ArgumentOutOfRangeException($"{nameof(rows)},{nameof(columns)}");
            }

            this.e = new ComplexHP[rows, columns];

            for (int i = 0; i < Rows; i++) {
                for (int j = 0; j < Columns; j++) {
                    e[i, j] = ComplexHP.Zero;
                }
            }
        }

        public ComplexMatrixHP(ComplexHP[,] m) : this(m, cloning: true) { }

        public ComplexMatrixHP(Complex[,] m) {
            e = new ComplexHP[m.GetLength(0), m.GetLength(1)];
            for (int i = 0; i < Rows; i++) {
                for (int j = 0; j < Columns; j++) {
                    e[i, j] = m[i, j];
                }
            }
        }

        public ComplexMatrixHP(MatrixHP real, MatrixHP imag) {
            if (real.Shape != imag.Shape) {
                throw new ArgumentException("mismatch size", $"{nameof(real)}, {nameof(imag)}");
            }

            this.e = new ComplexHP[real.Rows, real.Columns];

            for (int i = 0; i < Rows; i++) {
                for (int j = 0; j < Columns; j++) {
                    e[i, j] = (real[i, j], imag[i, j]);
                }
            }
        }

        public int Rows => e.GetLength(0);

        public int Columns => e.GetLength(1);

        public (int rows, int columns) Shape => (e.GetLength(0), e.GetLength(1));

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public int Size {
            get {
                if (!IsSquare(this)) {
                    throw new ArithmeticException("not square matrix");
                }

                return Rows;
            }
        }

        public static implicit operator ComplexHP[,](ComplexMatrixHP matrix) {
            return (ComplexHP[,])matrix.e.Clone();
        }

        public static implicit operator ComplexMatrixHP(ComplexHP[,] arr) {
            return new ComplexMatrixHP(arr);
        }

        public static implicit operator ComplexMatrixHP(Complex[,] arr) => new(arr);

        public static implicit operator ComplexMatrixHP(ComplexMatrix matrix) => new(matrix.e);

        public static explicit operator Complex[,](ComplexMatrixHP matrix) {
            Complex[,] ret = new Complex[matrix.Rows, matrix.Columns];
            for (int i = 0; i < matrix.Rows; i++) {
                for (int j = 0; j < matrix.Columns; j++) {
                    ret[i, j] = (Complex)matrix.e[i, j];
                }
            }
            return ret;
        }

        public static explicit operator ComplexMatrix(ComplexMatrixHP matrix) => (Complex[,])matrix;

        public static implicit operator ComplexMatrixHP(Matrix matrix) => (MatrixHP)matrix;

        public static implicit operator ComplexMatrixHP(MatrixHP matrix) {
            ComplexHP[,] ret = new ComplexHP[matrix.Rows, matrix.Columns];

            for (int i = 0; i < matrix.Rows; i++) {
                for (int j = 0; j < matrix.Columns; j++) {
                    ret[i, j] = matrix[i, j];
                }
            }

            return ret;
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public MatrixHP R {
            get {
                qdouble[,] ret = new qdouble[Rows, Columns];

                for (int i = 0; i < Rows; i++) {
                    for (int j = 0; j < Columns; j++) {
                        ret[i, j] = e[i, j].R;
                    }
                }

                return ret;
            }
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public MatrixHP I {
            get {
                qdouble[,] ret = new qdouble[Rows, Columns];

                for (int i = 0; i < Rows; i++) {
                    for (int j = 0; j < Columns; j++) {
                        ret[i, j] = e[i, j].I;
                    }
                }

                return ret;
            }
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public ComplexMatrixHP Conj => Conjugate(this);

        public static ComplexMatrixHP Conjugate(ComplexMatrixHP m) {
            ComplexHP[,] ret = new ComplexHP[m.Rows, m.Columns], e = m.e;

            for (int i = 0; i < ret.GetLength(0); i++) {
                for (int j = 0; j < ret.GetLength(1); j++) {
                    ret[i, j] = e[i, j].Conj;
                }
            }

            return new ComplexMatrixHP(ret, cloning: false);
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public ComplexMatrixHP T => Transpose(this);

        public static ComplexMatrixHP Transpose(ComplexMatrixHP m) {
            ComplexMatrixHP ret = new(m.Columns, m.Rows);

            for (int i = 0; i < m.Rows; i++) {
                for (int j = 0; j < m.Columns; j++) {
                    ret.e[j, i] = m.e[i, j];
                }
            }

            return ret;
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public ComplexMatrixHP H => Adjoint(this);

        public static ComplexMatrixHP Adjoint(ComplexMatrixHP m) {
            ComplexMatrixHP ret = new(m.Columns, m.Rows);

            for (int i = 0; i < m.Rows; i++) {
                for (int j = 0; j < m.Columns; j++) {
                    ret.e[j, i] = m.e[i, j].Conj;
                }
            }

            return ret;
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public ComplexMatrixHP Inverse => Invert(this);

        public static ComplexMatrixHP Invert(ComplexMatrixHP m) {
            if (IsZero(m) || !IsFinite(m)) {
                return Invalid(m.Columns, m.Rows);
            }
            if (m.Rows == m.Columns) {
                if (m.Rows == 1) {
                    return new ComplexMatrixHP(new ComplexHP[,] { { 1 / m.e[0, 0] } }, cloning: false);
                }
                if (m.Rows == 2) {
                    return Invert2x2(m);
                }
                if (m.Rows == 3) {
                    return Invert3x3(m);
                }

                return GaussianEliminate(m);
            }
            else if (m.Rows < m.Columns) {
                ComplexMatrixHP mh = m.H, mr = m * mh;
                return mh * InversePositiveHermitian(mr, enable_check_hermitian: false);
            }
            else {
                ComplexMatrixHP mh = m.H, mr = mh * m;
                return InversePositiveHermitian(mr, enable_check_hermitian: false) * mh;
            }
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public qdouble Norm =>
            IsFinite(this) ? (IsZero(this) ? qdouble.Zero : qdouble.Ldexp(qdouble.Sqrt(ScaleB(this, -MaxExponent).SquareNorm), MaxExponent))
            : !IsValid(this) ? qdouble.NaN : qdouble.PositiveInfinity;

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public qdouble SquareNorm {
            get {
                qdouble sum_sq = qdouble.Zero;

                for (int i = 0; i < Rows; i++) {
                    for (int j = 0; j < Columns; j++) {
                        sum_sq += e[i, j].SquareNorm;
                    }
                }

                return sum_sq;
            }
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public ComplexHP Sum {
            get {
                ComplexHP sum = ComplexHP.Zero;

                for (int i = 0; i < Rows; i++) {
                    for (int j = 0; j < Columns; j++) {
                        sum += e[i, j];
                    }
                }

                return sum;
            }
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public ComplexHP Mean => Sum / checked(Rows * Columns);

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public int MaxExponent {
            get {
                int max_exponent = int.MinValue + 1; // abs(int.minvalue) throw arithmetic exception

                for (int i = 0; i < Rows; i++) {
                    for (int j = 0; j < Columns; j++) {
                        max_exponent = int.Max(ComplexHP.ILogB(e[i, j]), max_exponent);
                    }
                }

                return max_exponent;
            }
        }

        public static ComplexMatrixHP ScaleB(ComplexMatrixHP matrix, int n) {
            ComplexMatrixHP ret = matrix.Copy();

            for (int i = 0; i < ret.Rows; i++) {
                for (int j = 0; j < ret.Columns; j++) {
                    ret.e[i, j] = ComplexHP.Ldexp(ret.e[i, j], n);
                }
            }

            return ret;
        }

        public ComplexVectorHP Horizontal(int row_index) {
            ComplexVectorHP ret = ComplexVectorHP.Zero(Columns);

            for (int i = 0; i < Columns; i++) {
                ret.v[i] = e[row_index, i];
            }

            return ret;
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public ComplexVectorHP[] Horizontals => (new ComplexVectorHP[Rows]).Select((_, idx) => Horizontal(idx)).ToArray();

        public ComplexVectorHP Vertical(int column_index) {
            ComplexVectorHP ret = ComplexVectorHP.Zero(Rows);

            for (int i = 0; i < Rows; i++) {
                ret.v[i] = e[i, column_index];
            }

            return ret;
        }

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public ComplexVectorHP[] Verticals => (new ComplexVectorHP[Columns]).Select((_, idx) => Vertical(idx)).ToArray();

        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public ComplexHP[] Diagonals {
            get {
                if (!IsSquare(this)) {
                    throw new ArithmeticException("not square matrix");
                }

                ComplexHP[] diagonals = new ComplexHP[Size];

                for (int i = 0; i < Size; i++) {
                    diagonals[i] = e[i, i];
                }

                return diagonals;
            }
        }

        public static ComplexMatrixHP FromDiagonals(ComplexHP[] vs) {
            ComplexHP[,] v = new ComplexHP[vs.Length, vs.Length];

            for (int i = 0; i < vs.Length; i++) {
                for (int j = 0; j < vs.Length; j++) {
                    v[i, j] = ComplexHP.Zero;
                }

                v[i, i] = vs[i];
            }

            return new ComplexMatrixHP(v, cloning: false);
        }

        public static ComplexVectorHP Flatten(ComplexMatrixHP matrix) {
            ComplexHP[] v = new ComplexHP[matrix.Rows * matrix.Columns];

            for (int i = 0, idx = 0; i < matrix.Rows; i++) {
                for (int j = 0; j < matrix.Columns; j++, idx++) {
                    v[idx] = matrix.e[i, j];
                }
            }

            return new ComplexVectorHP(v, cloning: false);
        }

        public static ComplexMatrixHP Zero(int rows, int columns) {
            return new ComplexMatrixHP(rows, columns);
        }

        public static ComplexMatrixHP Zero(int size) {
            return new ComplexMatrixHP(size, size);
        }

        public static ComplexMatrixHP Fill(int rows, int columns, ComplexHP value) {
            ComplexHP[,] v = new ComplexHP[rows, columns];

            for (int i = 0; i < rows; i++) {
                for (int j = 0; j < columns; j++) {
                    v[i, j] = value;
                }
            }

            return new ComplexMatrixHP(v, cloning: false);
        }

        public static ComplexMatrixHP Fill(int size, qdouble value) {
            return Fill(size, size, value);
        }

        public static ComplexMatrixHP Fill(int rows, int columns, qdouble value) {
            return Fill(rows, columns, (ComplexHP)value);
        }

        public static ComplexMatrixHP Identity(int size) {
            ComplexMatrixHP ret = new(size, size);

            for (int i = 0; i < size; i++) {
                for (int j = 0; j < size; j++) {
                    ret.e[i, j] = (i == j) ? ComplexHP.One : ComplexHP.Zero;
                }
            }

            return ret;
        }

        public static ComplexMatrixHP Invalid(int rows, int columns) {
            return Fill(rows, columns, value: qdouble.NaN);
        }

        public static ComplexMatrixHP Invalid(int size) {
            return Fill(size, value: qdouble.NaN);
        }

        public static bool IsSquare(ComplexMatrixHP matrix) {
            return matrix.Rows == matrix.Columns;
        }

        public static bool IsDiagonal(ComplexMatrixHP matrix) {
            if (!IsSquare(matrix)) {
                return false;
            }

            for (int i = 0; i < matrix.Rows; i++) {
                for (int j = 0; j < matrix.Columns; j++) {
                    if (i != j && !ComplexHP.IsZero(matrix.e[i, j])) {
                        return false;
                    }
                }
            }

            return true;
        }

        public static bool IsZero(ComplexMatrixHP matrix) {
            for (int i = 0; i < matrix.Rows; i++) {
                for (int j = 0; j < matrix.Columns; j++) {
                    if (!ComplexHP.IsZero(matrix.e[i, j])) {
                        return false;
                    }
                }
            }

            return true;
        }

        public static bool IsIdentity(ComplexMatrixHP matrix) {
            if (!IsSquare(matrix)) {
                return false;
            }

            for (int i = 0; i < matrix.Rows; i++) {
                for (int j = 0; j < matrix.Columns; j++) {
                    if (i == j) {
                        if (matrix.e[i, j] != ComplexHP.One) {
                            return false;
                        }
                    }
                    else {
                        if (!ComplexHP.IsZero(matrix.e[i, j])) {
                            return false;
                        }
                    }
                }
            }

            return true;
        }

        public static bool IsSymmetric(ComplexMatrixHP matrix) {
            if (!IsSquare(matrix)) {
                return false;
            }

            for (int i = 0; i < matrix.Rows; i++) {
                for (int j = i + 1; j < matrix.Columns; j++) {
                    if (matrix.e[i, j] != matrix.e[j, i]) {
                        return false;
                    }
                }
            }

            return true;
        }

        public static bool IsHermitian(ComplexMatrixHP matrix) {
            if (!IsSquare(matrix)) {
                return false;
            }

            for (int i = 0; i < matrix.Rows; i++) {
                for (int j = i; j < matrix.Columns; j++) {
                    if (matrix.e[i, j] != matrix.e[j, i].Conj) {
                        return false;
                    }
                }
            }

            return true;
        }

        public static bool IsFinite(ComplexMatrixHP matrix) {
            for (int i = 0; i < matrix.Rows; i++) {
                for (int j = 0; j < matrix.Columns; j++) {
                    if (!ComplexHP.IsFinite(matrix.e[i, j])) {
                        return false;
                    }
                }
            }

            return true;
        }

        public static bool IsInfinity(ComplexMatrixHP matrix) {
            if (!IsValid(matrix)) {
                return false;
            }

            for (int i = 0; i < matrix.Rows; i++) {
                for (int j = 0; j < matrix.Columns; j++) {
                    if (qdouble.IsInfinity(matrix.e[i, j].R)) {
                        return true;
                    }
                    if (qdouble.IsInfinity(matrix.e[i, j].I)) {
                        return true;
                    }
                }
            }

            return false;
        }

        public static bool IsValid(ComplexMatrixHP matrix) {
            if (matrix.Rows < 1 || matrix.Columns < 1) {
                return false;
            }

            for (int i = 0; i < matrix.Rows; i++) {
                for (int j = 0; j < matrix.Columns; j++) {
                    if (qdouble.IsNaN(matrix.e[i, j].R)) {
                        return false;
                    }
                    if (qdouble.IsNaN(matrix.e[i, j].I)) {
                        return false;
                    }
                }
            }

            return true;
        }

        public static bool IsRegular(ComplexMatrixHP matrix) {
            return IsFinite(Invert(matrix));
        }

        public override bool Equals(object obj) {
            return (obj is not null) && obj is ComplexMatrixHP matrix && matrix == this;
        }

        public override int GetHashCode() {
            return e.Length > 0 ? e[0, 0]?.GetHashCode() ?? 0 : 0;
        }

        public object Clone() {
            return new ComplexMatrixHP(e);
        }

        public ComplexMatrixHP Copy() {
            return new ComplexMatrixHP(e);
        }

        public IEnumerator<(int row_index, int column_index, ComplexHP val)> GetEnumerator() {
            for (int i = 0; i < Rows; i++) {
                for (int j = 0; j < Columns; j++) {
                    yield return (i, j, e[i, j]);
                }
            }
        }

        IEnumerator IEnumerable.GetEnumerator() => GetEnumerator();
    }
}
