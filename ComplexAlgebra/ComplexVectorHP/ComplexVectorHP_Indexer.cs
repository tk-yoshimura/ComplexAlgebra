using DoubleDoubleComplex;

namespace ComplexAlgebra {
    public partial class ComplexVectorHP {
        public ComplexHP this[int index] {
            get => v[index];
            set => v[index] = value;
        }

        public ComplexHP this[Index index] {
            get => v[index.GetOffset(Dim)];
            set => v[index.GetOffset(Dim)] = value;
        }

        public ComplexVectorHP this[Range range] {
            get {
                (int index, int counts) = range.GetOffsetAndLength(Dim);

                ComplexHP[] ret = new ComplexHP[counts];
                for (int i = 0; i < counts; i++) {
                    ret[i] = v[i + index];
                }

                return new(ret);
            }

            set {
                (int index, int counts) = range.GetOffsetAndLength(Dim);

                if (value.Dim != counts) {
                    throw new ArgumentOutOfRangeException(nameof(range));
                }

                for (int i = 0; i < counts; i++) {
                    v[i + index] = value.v[i];
                }
            }
        }

        public ComplexVectorHP this[int[] indexes] {
            get {
                ComplexHP[] ret = new ComplexHP[indexes.Length];
                for (int i = 0; i < indexes.Length; i++) {
                    ret[i] = v[indexes[i]];
                }

                return new(ret);
            }

            set {
                if (value.Dim != indexes.Length) {
                    throw new ArgumentException("invalid size", nameof(indexes));
                }

                for (int i = 0; i < indexes.Length; i++) {
                    v[indexes[i]] = value.v[i];
                }
            }
        }

        public ComplexVectorHP this[IEnumerable<int> indexes] {
            get => this[indexes.ToArray()];
            set => this[indexes.ToArray()] = value;
        }
    }
}
