using System.Text;

namespace ComplexAlgebra {
    public partial class ComplexMatrixHP {
        public override string ToString() => ToString(null, null);

        public string ToString(string format) => ToString(format, null);

        public string ToString(string format, IFormatProvider provider) {
            if (!IsValid(this)) {
                return "invalid";
            }

            StringBuilder str = new("[ ");
            for (int i = 0; i < Rows; i++) {
                if (i > 0) {
                    str.Append(", ");
                }
                str.Append("[ ");
                for (int j = 0; j < Columns; j++) {
                    if (j > 0) {
                        str.Append(", ");
                    }
                    str.Append(e[i, j].ToString(format, provider));
                }
                str.Append(" ]");
            }
            str.Append(" ]");

            return str.ToString();
        }
    }
}
