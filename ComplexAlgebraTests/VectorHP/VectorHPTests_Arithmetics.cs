using ComplexAlgebra;
using DoubleDouble;
using DoubleDoubleComplex;
using static ComplexAlgebraTests.HighPrecisionTestCase;

namespace ComplexAlgebraTests {
    public partial class ComplexVectorHPTests {
        [TestMethod]
        [DataRow(2)]
        [DataRow(4)]
        [DataRow(9)]
        public void ElementwiseArithmeticMatchesEachComplexOperation(int dimension) {
            ComplexVectorHP a = VectorHPTestCases.Dense(dimension, 1241), b = VectorHPTestCases.Dense(dimension, 2389);
            ComplexVectorHP sum = a + b, difference = a - b, product = a * b, quotient = a / b;

            for (int i = 0; i < dimension; i++) {
                Assert.AreEqual(a[i] + b[i], sum[i]);
                Assert.AreEqual(a[i] - b[i], difference[i]);
                Assert.AreEqual(a[i] * b[i], product[i]);
                Assert.AreEqual(a[i] / b[i], quotient[i]);
            }
        }

        [TestMethod]
        public void ComplexScalarArithmeticWorksOnBothSides() {
            ComplexVectorHP vector = VectorHPTestCases.Components;
            ComplexHP scalar = (qdouble.Ln2, -qdouble.Pi);
            ComplexVectorHP sum = vector + scalar, reverseSum = scalar + vector;
            ComplexVectorHP difference = vector - scalar, reverseDifference = scalar - vector;
            ComplexVectorHP product = vector * scalar, reverseProduct = scalar * vector;
            ComplexVectorHP quotient = vector / scalar, reverseQuotient = scalar / vector;

            foreach ((int i, ComplexHP v) in vector) {
                Assert.AreEqual(v + scalar, sum[i]);
                Assert.AreEqual(scalar + v, reverseSum[i]);
                Assert.AreEqual(v - scalar, difference[i]);
                Assert.AreEqual(scalar - v, reverseDifference[i]);
                Assert.AreEqual(v * scalar, product[i]);
                Assert.AreEqual(scalar * v, reverseProduct[i]);
                AssertNear((v / scalar - quotient[i]).Norm);
                AssertNear((scalar / v - reverseQuotient[i]).Norm);
            }
        }

        [TestMethod]
        public void RealScalarArithmeticWorksOnBothSides() {
            ComplexVectorHP vector = VectorHPTestCases.Components;
            qdouble scalar = qdouble.E;
            ComplexVectorHP sum = vector + scalar, reverseSum = scalar + vector;
            ComplexVectorHP difference = vector - scalar, reverseDifference = scalar - vector;
            ComplexVectorHP product = vector * scalar, reverseProduct = scalar * vector;
            ComplexVectorHP quotient = vector / scalar, reverseQuotient = scalar / vector;

            foreach ((int i, ComplexHP v) in vector) {
                Assert.AreEqual(v + scalar, sum[i]);
                Assert.AreEqual(scalar + v, reverseSum[i]);
                Assert.AreEqual(v - scalar, difference[i]);
                Assert.AreEqual(scalar - v, reverseDifference[i]);
                Assert.AreEqual(v * scalar, product[i]);
                Assert.AreEqual(scalar * v, reverseProduct[i]);
                AssertNear((v / scalar - quotient[i]).Norm);
                AssertNear((scalar / v - reverseQuotient[i]).Norm);
            }
        }

        [TestMethod]
        public void UnarySignsDoNotChangeTheSource() {
            ComplexVectorHP vector = VectorHPTestCases.Components;
            ComplexVectorHP negative = -vector;

            Assert.AreEqual(vector, +vector);
            Assert.AreEqual(vector, -negative);
            Assert.AreEqual(VectorHPTestCases.Components, vector);
        }

        [TestMethod]
        public void ArithmeticRetainsDigitsBeyondDoubleDouble() {
            ComplexHP rounded = ((ddouble)qdouble.Pi, (ddouble)qdouble.E);
            ComplexHP original = (qdouble.Pi, qdouble.E);
            ComplexVectorHP vector = new(original, original);
            ComplexHP residual = (qdouble.Pi - rounded.R, qdouble.E - rounded.I);

            Assert.IsFalse(ComplexHP.IsZero(residual));
            Assert.AreEqual(new ComplexVectorHP(residual, residual), vector - rounded);
        }

        [TestMethod]
        public void SumMeanAndDistanceMatchAnalyticResults() {
            ComplexVectorHP vector = VectorHPTestCases.Sequence, zero = ComplexVectorHP.Zero(vector.Dim);

            Assert.AreEqual((ComplexHP)(21, -3), vector.Sum);
            Assert.AreEqual((ComplexHP)(3.5, -0.5), vector.Mean);
            Assert.AreEqual((qdouble)182, vector.SquareNorm);
            Assert.AreEqual((qdouble)182, ComplexVectorHP.SquareDistance(vector, zero));
            Assert.AreEqual(qdouble.Sqrt(182), ComplexVectorHP.Distance(vector, zero));
        }

        [TestMethod]
        public void DotConjugatesTheSecondOperand() {
            ComplexVectorHP a = new ComplexHP[] { (2, 4), (-4, 2), 0 };
            ComplexVectorHP b = new ComplexHP[] { (9, 3), (6, 6), 9 };

            Assert.AreEqual((ComplexHP)(18, 66), ComplexVectorHP.Dot(a, b));
            Assert.AreEqual((ComplexHP)(18, -66), ComplexVectorHP.Dot(b, a));
            AssertNear((ComplexVectorHP.Dot(a, a) - a.SquareNorm).Norm);
        }

        [TestMethod]
        public void PolynomialSupportsScalarVectorAndEmptyCoefficients() {
            ComplexVectorHP coefficients = new ComplexHP[] { (qdouble.Pi, 1), (-1, 2), (2, -1) };
            ComplexVectorHP x = VectorHPTestCases.Components;
            ComplexVectorHP values = ComplexVectorHP.Polynomial(x, coefficients);

            foreach ((int i, ComplexHP value) in x) {
                ComplexHP expected = coefficients[0] + coefficients[1] * value + coefficients[2] * (value * value);
                AssertNear((expected - ComplexVectorHP.Polynomial(value, coefficients)).Norm);
                AssertNear((expected - values[i]).Norm);
            }
            Assert.AreEqual(ComplexVectorHP.Zero(x.Dim), ComplexVectorHP.Polynomial(x, ComplexVectorHP.Zero(0)));
        }

        [TestMethod]
        public void BinaryOperationsRejectDifferentDimensions() {
            ComplexVectorHP a = VectorHPTestCases.Components, b = ComplexVectorHP.Zero(3);

            Assert.ThrowsExactly<ArgumentException>(() => _ = a + b);
            Assert.ThrowsExactly<ArgumentException>(() => _ = a - b);
            Assert.ThrowsExactly<ArgumentException>(() => _ = a * b);
            Assert.ThrowsExactly<ArgumentException>(() => _ = a / b);
            Assert.ThrowsExactly<ArgumentException>(() => ComplexVectorHP.Dot(a, b));
        }
    }
}
