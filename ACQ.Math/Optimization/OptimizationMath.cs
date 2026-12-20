using System;

namespace ACQ.Math.Optimization
{
    internal static class OptimizationMath
    {
        public static double Abs(double value) { return System.Math.Abs(value); }
        public static int Abs(int value) { return System.Math.Abs(value); }
        public static double Max(double left, double right) { return System.Math.Max(left, right); }
        public static int Max(int left, int right) { return System.Math.Max(left, right); }
        public static double Min(double left, double right) { return System.Math.Min(left, right); }
        public static int Min(int left, int right) { return System.Math.Min(left, right); }
        public static double Sqrt(double value) { return System.Math.Sqrt(value); }
        public static double Pow(double value, double exponent) { return System.Math.Pow(value, exponent); }
        public static double Sin(double value) { return System.Math.Sin(value); }
        public static double Cos(double value) { return System.Math.Cos(value); }
        public static double Exp(double value) { return System.Math.Exp(value); }
        public static double Log(double value) { return System.Math.Log(value); }
        public static double Floor(double value) { return System.Math.Floor(value); }
        public static double Ceiling(double value) { return System.Math.Ceiling(value); }
        public static double Round(double value) { return System.Math.Round(value); }
        public static double Sign(double value) { return System.Math.Sign(value); }
        public static double Atan(double value) { return System.Math.Atan(value); }
        public static double Acos(double value) { return System.Math.Acos(value); }
        public static double Asin(double value) { return System.Math.Asin(value); }
        public static double Tan(double value) { return System.Math.Tan(value); }
    }
}
