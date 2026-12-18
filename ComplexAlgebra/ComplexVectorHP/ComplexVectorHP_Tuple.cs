using DoubleDoubleComplex;

namespace ComplexAlgebra {
    public partial class ComplexVectorHP {
        public static implicit operator ComplexVectorHP((ComplexHP x, ComplexHP y) v) {
            return new ComplexVectorHP([v.x, v.y], cloning: false);
        }

        public void Deconstruct(out ComplexHP x, out ComplexHP y) {
            if (Dim != 2) {
                throw new InvalidOperationException($"vector dim={Dim}");
            }

            (x, y) = (v[0], v[1]);
        }

        public static implicit operator ComplexVectorHP((ComplexHP x, ComplexHP y, ComplexHP z) v) {
            return new ComplexVectorHP([v.x, v.y, v.z], cloning: false);
        }

        public void Deconstruct(out ComplexHP x, out ComplexHP y, out ComplexHP z) {
            if (Dim != 3) {
                throw new InvalidOperationException($"vector dim={Dim}");
            }

            (x, y, z) = (v[0], v[1], v[2]);
        }

        public static implicit operator ComplexVectorHP((ComplexHP x, ComplexHP y, ComplexHP z, ComplexHP w) v) {
            return new ComplexVectorHP([v.x, v.y, v.z, v.w], cloning: false);
        }

        public void Deconstruct(out ComplexHP x, out ComplexHP y, out ComplexHP z, out ComplexHP w) {
            if (Dim != 4) {
                throw new InvalidOperationException($"vector dim={Dim}");
            }

            (x, y, z, w) = (v[0], v[1], v[2], v[3]);
        }

        public static implicit operator ComplexVectorHP((ComplexHP e0, ComplexHP e1, ComplexHP e2, ComplexHP e3, ComplexHP e4) v) {
            return new ComplexVectorHP([v.e0, v.e1, v.e2, v.e3, v.e4], cloning: false);
        }

        public void Deconstruct(out ComplexHP e0, out ComplexHP e1, out ComplexHP e2, out ComplexHP e3, out ComplexHP e4) {
            if (Dim != 5) {
                throw new InvalidOperationException($"vector dim={Dim}");
            }

            (e0, e1, e2, e3, e4) = (v[0], v[1], v[2], v[3], v[4]);
        }

        public static implicit operator ComplexVectorHP((ComplexHP e0, ComplexHP e1, ComplexHP e2, ComplexHP e3, ComplexHP e4, ComplexHP e5) v) {
            return new ComplexVectorHP([v.e0, v.e1, v.e2, v.e3, v.e4, v.e5], cloning: false);
        }

        public void Deconstruct(out ComplexHP e0, out ComplexHP e1, out ComplexHP e2, out ComplexHP e3, out ComplexHP e4, out ComplexHP e5) {
            if (Dim != 6) {
                throw new InvalidOperationException($"vector dim={Dim}");
            }

            (e0, e1, e2, e3, e4, e5) = (v[0], v[1], v[2], v[3], v[4], v[5]);
        }

        public static implicit operator ComplexVectorHP((ComplexHP e0, ComplexHP e1, ComplexHP e2, ComplexHP e3, ComplexHP e4, ComplexHP e5, ComplexHP e6) v) {
            return new ComplexVectorHP([v.e0, v.e1, v.e2, v.e3, v.e4, v.e5, v.e6], cloning: false);
        }

        public void Deconstruct(out ComplexHP e0, out ComplexHP e1, out ComplexHP e2, out ComplexHP e3, out ComplexHP e4, out ComplexHP e5, out ComplexHP e6) {
            if (Dim != 7) {
                throw new InvalidOperationException($"vector dim={Dim}");
            }

            (e0, e1, e2, e3, e4, e5, e6) = (v[0], v[1], v[2], v[3], v[4], v[5], v[6]);
        }

        public static implicit operator ComplexVectorHP((ComplexHP e0, ComplexHP e1, ComplexHP e2, ComplexHP e3, ComplexHP e4, ComplexHP e5, ComplexHP e6, ComplexHP e7) v) {
            return new ComplexVectorHP([v.e0, v.e1, v.e2, v.e3, v.e4, v.e5, v.e6, v.e7], cloning: false);
        }

        public void Deconstruct(out ComplexHP e0, out ComplexHP e1, out ComplexHP e2, out ComplexHP e3, out ComplexHP e4, out ComplexHP e5, out ComplexHP e6, out ComplexHP e7) {
            if (Dim != 8) {
                throw new InvalidOperationException($"vector dim={Dim}");
            }

            (e0, e1, e2, e3, e4, e5, e6, e7) = (v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7]);
        }
    }
}
