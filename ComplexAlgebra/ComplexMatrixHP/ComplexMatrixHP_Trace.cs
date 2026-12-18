using DoubleDoubleComplex;
using System.Diagnostics;

namespace ComplexAlgebra {
    public partial class ComplexMatrixHP {
        [DebuggerBrowsable(DebuggerBrowsableState.Never)]
        public ComplexHP Trace {
            get {
                ComplexHP sum = ComplexHP.Zero;
                foreach (var diagonal in Diagonals) {
                    sum += diagonal;
                }

                return sum;
            }
        }
    }
}
