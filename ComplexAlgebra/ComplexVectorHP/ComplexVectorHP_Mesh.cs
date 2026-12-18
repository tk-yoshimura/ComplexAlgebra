using DoubleDoubleComplex;

namespace ComplexAlgebra {
    public partial class ComplexVectorHP {
        public static (ComplexVectorHP x, ComplexVectorHP y) MeshGrid(ComplexVectorHP x, ComplexVectorHP y) {
            int n = checked(x.Dim * y.Dim);

            ComplexHP[] rx = x.v, ry = y.v;
            ComplexHP[] vx = new ComplexHP[n], vy = new ComplexHP[n];

            for (int i = 0, idx = 0; i < y.Dim; i++) {
                for (int j = 0; j < x.Dim; j++, idx++) {
                    vx[idx] = rx[j];
                    vy[idx] = ry[i];
                }
            }

            return (
                new ComplexVectorHP(vx, cloning: false),
                new ComplexVectorHP(vy, cloning: false)
            );
        }

        public static (ComplexVectorHP x, ComplexVectorHP y, ComplexVectorHP z) MeshGrid(ComplexVectorHP x, ComplexVectorHP y, ComplexVectorHP z) {
            int n = checked(x.Dim * y.Dim * z.Dim);

            ComplexHP[] rx = x.v, ry = y.v, rz = z.v;
            ComplexHP[] vx = new ComplexHP[n], vy = new ComplexHP[n], vz = new ComplexHP[n];

            for (int i = 0, idx = 0; i < z.Dim; i++) {
                for (int j = 0; j < y.Dim; j++) {
                    for (int k = 0; k < x.Dim; k++, idx++) {
                        vx[idx] = rx[k];
                        vy[idx] = ry[j];
                        vz[idx] = rz[i];
                    }
                }
            }

            return (
                new ComplexVectorHP(vx, cloning: false),
                new ComplexVectorHP(vy, cloning: false),
                new ComplexVectorHP(vz, cloning: false)
            );
        }

        public static (ComplexVectorHP x, ComplexVectorHP y, ComplexVectorHP z, ComplexVectorHP w) MeshGrid(ComplexVectorHP x, ComplexVectorHP y, ComplexVectorHP z, ComplexVectorHP w) {
            int n = checked(x.Dim * y.Dim * z.Dim * w.Dim);

            ComplexHP[] rx = x.v, ry = y.v, rz = z.v, rw = w.v;
            ComplexHP[] vx = new ComplexHP[n], vy = new ComplexHP[n], vz = new ComplexHP[n], vw = new ComplexHP[n];

            for (int i = 0, idx = 0; i < w.Dim; i++) {
                for (int j = 0; j < z.Dim; j++) {
                    for (int k = 0; k < y.Dim; k++) {
                        for (int m = 0; m < x.Dim; m++, idx++) {
                            vx[idx] = rx[m];
                            vy[idx] = ry[k];
                            vz[idx] = rz[j];
                            vw[idx] = rw[i];
                        }
                    }
                }
            }

            return (
                new ComplexVectorHP(vx, cloning: false),
                new ComplexVectorHP(vy, cloning: false),
                new ComplexVectorHP(vz, cloning: false),
                new ComplexVectorHP(vw, cloning: false)
            );
        }
    }
}
