import java.math.BigInteger;
import java.util.*;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

public class file1 {

    // Convert base-n string to BigInteger
    static BigInteger baseToBigInt(String s, int base) {
        return new BigInteger(s, base);
    }

    // Solve linear system Ax = b using Gaussian elimination (double)
    static double[] solveCoefficients(long[] roots) {
        int k = roots.length;
        int m = k - 1;
        double[][] A = new double[k][m];
        double[] b = new double[k];

        for (int i = 0; i < k; i++) {
            long r = roots[i];
            long pow = 1;
            for (int j = 0; j < m; j++) {
                A[i][j] = pow;
                pow *= r;
            }
            b[i] = -pow; // -r^m
        }

        // Gaussian elimination
        for (int i = 0; i < m; i++) {
            // Pivot
            int pivot = i;
            for (int r = i + 1; r < k; r++) {
                if (Math.abs(A[r][i]) > Math.abs(A[pivot][i])) pivot = r;
            }
            if (Math.abs(A[pivot][i]) < 1e-15) {
                System.err.println("Matrix is singular or near singular");
                System.exit(1);
            }
            if (pivot != i) {
                double[] tempRow = A[i];
                A[i] = A[pivot];
                A[pivot] = tempRow;

                double tempVal = b[i];
                b[i] = b[pivot];
                b[pivot] = tempVal;
            }

            double pivotVal = A[i][i];
            for (int c = i; c < m; c++) A[i][c] /= pivotVal;
            b[i] /= pivotVal;

            for (int r = 0; r < k; r++) {
                if (r != i) {
                    double factor = A[r][i];
                    for (int c = i; c < m; c++) A[r][c] -= factor * A[i][c];
                    b[r] -= factor * b[i];
                }
            }
        }

        double[] coeffs = new double[k];
        for (int i = 0; i < m; i++) coeffs[i] = b[i];
        coeffs[m] = 1.0; // a_m = 1 fixed

        return coeffs;
    }

    // Simple JSON parsing for the format given
    static Map<Integer, Pair<Integer, String>> parseInputJSON(String json) {
        Map<Integer, Pair<Integer, String>> roots = new TreeMap<>();
        Pattern keysPattern = Pattern.compile("\"keys\"\\s*:\\s*\\{[^}]*\"n\"\\s*:\\s*(\\d+),[^}]*\"k\"\\s*:\\s*(\\d+)[^}]*\\}");
        Matcher keysMatcher = keysPattern.matcher(json);
        if (!keysMatcher.find()) {
            System.err.println("Invalid JSON format (missing keys)");
            System.exit(1);
        }
        int n = Integer.parseInt(keysMatcher.group(1));
        int k = Integer.parseInt(keysMatcher.group(2));

        Pattern rootPattern = Pattern.compile("\"(\\d+)\"\\s*:\\s*\\{\\s*\"base\"\\s*:\\s*\"(\\d+)\",\\s*\"value\"\\s*:\\s*\"([0-9a-fA-F]+)\"\\s*}");
        Matcher rootMatcher = rootPattern.matcher(json);

        while (rootMatcher.find()) {
            int key = Integer.parseInt(rootMatcher.group(1));
            int base = Integer.parseInt(rootMatcher.group(2));
            String value = rootMatcher.group(3);
            roots.put(key, new Pair<>(base, value));
        }

        return roots;
    }

    static class Pair<U, V> {
        public U first;
        public V second;
        public Pair(U first, V second) {
            this.first = first;
            this.second = second;
        }
    }

    public static void main(String[] args) {
        String jsonInput = """
        {
            "keys": {
                "n": 4,
                "k": 3
            },
            "1": {
                "base": "10",
                "value": "4"
            },
            "2": {
                "base": "2",
                "value": "111"
            },
            "3": {
                "base": "10",
                "value": "12"
            },
            "6": {
                "base": "4",
                "value": "213"
            }
        }
        """;

        Map<Integer, Pair<Integer, String>> rootsMap = parseInputJSON(jsonInput);

        int k = 0;
        Pattern keysPattern = Pattern.compile("\"keys\"\\s*:\\s*\\{[^}]*\"k\"\\s*:\\s*(\\d+)[^}]*\\}");
        Matcher keysMatcher = keysPattern.matcher(jsonInput);
        if (keysMatcher.find()) {
            k = Integer.parseInt(keysMatcher.group(1));
        }

        List<Long> roots = new ArrayList<>();
        for (Map.Entry<Integer, Pair<Integer, String>> e : rootsMap.entrySet()) {
            if (roots.size() == k) break;
            int base = e.getValue().first;
            String val = e.getValue().second;

            BigInteger bigVal = baseToBigInt(val, base);
            if (bigVal.bitLength() > 63) {
                System.err.println("Value too large for long");
                System.exit(1);
            }
            roots.add(bigVal.longValue());
        }

        long[] rootsArray = roots.stream().mapToLong(Long::longValue).toArray();
        double[] coeffs = solveCoefficients(rootsArray);

        System.out.println("Polynomial Coefficients (a0 ... a_m):");
        for (int i = 0; i < coeffs.length; i++) {
            System.out.printf("a_%d = %.6f\n", i, coeffs[i]);
        }
    }
}
