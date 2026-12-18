using System.Text;

namespace ComplexAlgebra {
    public partial class ComplexVectorHP {
        public override string ToString() => ToString(null, null);

        public string ToString(string format) => ToString(format, null);

        public string ToString(string format, IFormatProvider provider) {
            if (!IsValid(this)) {
                return "invalid";
            }

            StringBuilder str = new("[ ");
            for (int i = 0; i < Dim; i++) {
                if (i > 0) {
                    str.Append(", ");
                }
                str.Append(v[i].ToString(format, provider));
            }
            str.Append(" ]");

            return str.ToString();
        }
    }
}
