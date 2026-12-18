using Algebra;
using ComplexAlgebra;
using DoubleDouble;
using DoubleDoubleComplex;

namespace ComplexAlgebraTests {
    [TestClass]
    public class HighPrecisionTests {
        [TestMethod]
        public void VectorOperationsPreserveBothHighPrecisionComponents() {
            const string digits = "1.234567890123456789012345678901234567890123456789012345678901234";
            qdouble real = qdouble.Parse(digits), imag = qdouble.Pi;
            ComplexVectorHP vector = ComplexVectorHP.Concat($"{digits}-2e-40i", (ComplexHP)(real, imag));
            ComplexVectorHP expected = new ComplexHP[] { (real, qdouble.Parse("-2e-40")), (real, imag) };

            Assert.AreEqual(expected, vector);
            Assert.AreEqual(expected.GetHashCode(), vector.GetHashCode());
            Assert.AreEqual(real, vector.R[0]);
            Assert.AreEqual(imag, vector.I[1]);
            Assert.AreNotEqual(real, (qdouble)((ComplexVector)vector)[0].R);
            Assert.AreEqual(vector, vector.Horizontal[0, ..]);
            Assert.AreEqual(vector.Conj, ComplexVectorHP.Func(ComplexHP.Conjugate, vector));
            StringAssert.Contains(vector.ToString(), real.ToString());
        }

        [TestMethod]
        public void SolveAndLuRetainAPivotBelowDoubleDoublePrecision() {
            qdouble small = qdouble.Ldexp(qdouble.One, -150);
            ComplexMatrixHP matrix = ComplexMatrixHP.Identity(4);
            matrix[0, 0] = (small, small);
            matrix[0, 1] = (2, 3);
            matrix[1, 2] = (4, -2);
            ComplexVectorHP expected = new((2, -1), (1, 1), (-2, 3), (1, 0));

            ComplexVectorHP actual = ComplexMatrixHP.Solve(matrix, matrix * expected);
            (MatrixHP permutation, ComplexMatrixHP lower, ComplexMatrixHP upper) = ComplexMatrixHP.LU(matrix);

            Assert.IsTrue((expected - actual).Norm < 1e-14);
            Assert.IsTrue(((ComplexMatrixHP)permutation * matrix - lower * upper).Norm < 1e-59);
            Assert.IsTrue((matrix * matrix.Inverse - ComplexMatrixHP.Identity(4)).Norm < 1e-14);
        }

        [TestMethod]
        public void SmallMatrixInverseScalesDeterminantBeforeDivision() {
            ComplexMatrixHP matrix = ComplexMatrixHP.Zero(2);
            matrix[0, 0] = qdouble.Ldexp((qdouble)1.5, 1023);
            matrix[1, 1] = qdouble.Ldexp((qdouble)1.5, 1023);

            Assert.IsTrue((matrix * matrix.Inverse - ComplexMatrixHP.Identity(2)).Norm < 1e-14);
        }

        [TestMethod]
        public void QrReconstructsAComplexMatrixAtHighPrecision() {
            ComplexMatrixHP matrix = new ComplexHP[,] {
                { (qdouble.Pi, 1), (-2, 1), (1, 2) },
                { (0, 2), (3, 1), (1, 4) },
                { (2, 1), (1, -2), (qdouble.E, 3) }
            };

            (ComplexMatrixHP q, ComplexMatrixHP r) = ComplexMatrixHP.QR(matrix);

            Assert.IsTrue((matrix - q * r).Norm < 1e-59);
            Assert.IsTrue((q.H * q - ComplexMatrixHP.Identity(3)).Norm < 1e-59);
            Assert.IsTrue(ComplexHP.IsZero(r[1, 0]));
        }

        [TestMethod]
        public void CholeskyUsesRealPositivePivotsForComplexHermitianMatrices() {
            ComplexMatrixHP matrix = new ComplexHP[,] {
                { (4, 0), (2, -1) },
                { (2, 1), (3, 0) }
            };
            ComplexMatrixHP lower = ComplexMatrixHP.Cholesky(matrix);
            ComplexVectorHP expected = new ComplexHP[] { (qdouble.Pi, 1), (2, -1) };

            Assert.IsTrue((matrix - lower * lower.H).Norm < 1e-59);
            Assert.IsTrue((expected - ComplexMatrixHP.SolvePositiveHermitian(matrix, matrix * expected)).Norm < 1e-59);
            Assert.IsFalse(ComplexMatrixHP.IsValid(ComplexMatrixHP.Cholesky(-matrix)));
        }

        [TestMethod]
        public void EigenpairsOfComplexMatrixHaveHighPrecisionResiduals() {
            ComplexMatrixHP matrix = new ComplexHP[,] {
                { (-1, -4), (-2, 1), (-6, -2) },
                { (7, 6), (2, 4), (-6, 6) },
                { (6, -2), (4, -1), (7, 1) }
            };

            (ComplexHP[] values, ComplexVectorHP[] vectors) = ComplexMatrixHP.EigenValueVectors(matrix);
            ComplexHP[] values_only = ComplexMatrixHP.EigenValues(matrix);

            for (int i = 0; i < values.Length; i++) {
                qdouble residual = (matrix * vectors[i] - values[i] * vectors[i]).Norm;
                Assert.IsTrue(residual < 1e-58, $"Eigenpair {i} residual was {residual}.");
                Assert.IsTrue(ComplexHP.IsZero(values[i] - values_only[i]));
            }
        }

        [TestMethod]
        public void SvdReconstructsRankDeficientComplexRectangularMatrices() {
            ComplexMatrixHP tall = new ComplexHP[,] {
                { (1, 2), (-2, 1) },
                { (3, 4), (-4, 3) },
                { (5, 6), (-6, 5) }
            };

            foreach (ComplexMatrixHP matrix in new[] { tall, tall.H }) {
                (ComplexMatrixHP u, ComplexVectorHP s, ComplexMatrixHP v) = ComplexMatrixHP.SVD(matrix);
                ComplexMatrixHP diagonal = ComplexMatrixHP.Zero(matrix.Rows, matrix.Columns);
                for (int i = 0; i < s.Dim; i++) {
                    diagonal[i, i] = s[i];
                }

                Assert.IsTrue(ComplexHP.IsZero(s[1]));
                Assert.IsTrue((matrix - u * diagonal * v.H).Norm < 1e-59);
                Assert.IsTrue((u.H * u - ComplexMatrixHP.Identity(matrix.Rows)).Norm < 1e-59);
                Assert.IsTrue((v.H * v - ComplexMatrixHP.Identity(matrix.Columns)).Norm < 1e-59);
            }
        }
    }
}
