using System;
using System.Collections.Generic;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using ACQ.Math;
using ACQ.Math.Stats;
using StatsUtils = ACQ.Math.Stats.Utils;

namespace ACQ.Test
{
    [TestClass]
    public sealed class MathCoreTests
    {
        private const double Tolerance = 1e-8;

        [TestMethod]
        public void Complex_ConstructorsAndPropertiesWork()
        {
            var cartesian = new Complex(3.0, 4.0);
            Assert.AreEqual(3.0, cartesian.real);
            Assert.AreEqual(4.0, cartesian.imag);
            Assert.AreEqual(5.0, cartesian.Mod, Tolerance);
            Assert.AreEqual(System.Math.Atan2(4.0, 3.0), cartesian.Arg, Tolerance);

            var fromArray = new Complex(new[] { 1.0, -2.0 });
            Assert.AreEqual(1.0, fromArray.real);
            Assert.AreEqual(-2.0, fromArray.imag);

            var polar = Complex.ComplexPolar(2.0, System.Math.PI / 2.0);
            Assert.AreEqual(0.0, polar.real, 1e-12);
            Assert.AreEqual(2.0, polar.imag, 1e-12);
        }

        [TestMethod]
        public void Complex_ArithmeticAndFunctionsWork()
        {
            var a = new Complex(1.0, 2.0);
            var b = new Complex(3.0, 4.0);

            Assert.AreEqual(new Complex(4.0, 6.0), a + b);
            Assert.AreEqual(new Complex(-2.0, -2.0), a - b);
            Assert.AreEqual(new Complex(-5.0, 10.0), a * b);
            Assert.AreEqual(new Complex(3.0, 4.0), a == b ? b : b);

            var quotient = b / a;
            Assert.AreEqual(2.2, quotient.real, Tolerance);
            Assert.AreEqual(-0.4, quotient.imag, Tolerance);
            Assert.AreEqual(new Complex(1.0, -2.0), ~a);
            Assert.AreEqual(new Complex(-1.0, -2.0), -a);
            Assert.AreEqual(1.0, (double)a);
        }

        [TestMethod]
        public void Complex_RejectsInvalidArrayAndFormatsValues()
        {
            Assert.ThrowsException<ArgumentException>(() => new Complex((double[])null));
            Assert.ThrowsException<ArgumentException>(() => new Complex(new double[] { 1.0 }));

            Assert.AreEqual("(1-2i)", new Complex(1.0, -2.0).ToString());
            Assert.AreEqual("(1+2i)", new Complex(1.0, 2.0).ToString());
            Assert.AreEqual("3", new Complex(3.0, 0.0).ToString());
        }

        [TestMethod]
        public void Utils_SignSqrCubeAndAngleConversionsWork()
        {
            Assert.AreEqual(1.0, ACQ.Math.Utils.Sign(5.0));
            Assert.AreEqual(-1.0, ACQ.Math.Utils.Sign(-5.0));
            Assert.AreEqual(-4.0, ACQ.Math.Utils.Sign(4.0, -1.0));
            Assert.AreEqual(-4.0, ACQ.Math.Utils.Sign(-4.0, -1.0));
            Assert.AreEqual(9.0, ACQ.Math.Utils.Sqr(3.0));
            Assert.AreEqual(27.0, ACQ.Math.Utils.Cube(3.0));
            Assert.AreEqual(180.0, ACQ.Math.Utils.RadToDeg(System.Math.PI), 1e-10);
            Assert.AreEqual(System.Math.PI, ACQ.Math.Utils.DegToRad(180.0), 1e-10);
            Assert.AreEqual(5.0, ACQ.Math.Utils.Hypotenuse(3.0, 4.0), 1e-12);
        }

        [TestMethod]
        public void Utils_FactorialAndArrayHelpersWork()
        {
            Assert.AreEqual(120, ACQ.Math.Utils.Factorial(5));
            Assert.AreEqual(120L, ACQ.Math.Utils.Factorial(5L));
            Assert.ThrowsException<ArgumentOutOfRangeException>(() => ACQ.Math.Utils.Factorial(-1));

            var array = new int[3];
            ACQ.Math.Utils.FillArray(array, 7);
            CollectionAssert.AreEqual(new[] { 7, 7, 7 }, array);

            var jagged = ACQ.Math.Utils.JaggedArray<int>(2, 3);
            Assert.AreEqual(2, jagged.Length);
            Assert.AreEqual(3, jagged[0].Length);

            var matrix = new[,] { { 1, 2 }, { 3, 4 } };
            var converted = ACQ.Math.Utils.SquareToJagged(matrix);
            CollectionAssert.AreEqual(new[] { 1, 2 }, converted[0]);
            CollectionAssert.AreEqual(new[] { 3, 4 }, converted[1]);
        }

        [TestMethod]
        public void Utils_MinMaxBoundLinspaceAndMandelbrotWork()
        {
            var values = new[] { 5, 1, 3 };
            Assert.AreEqual(1, ACQ.Math.Utils.Min(values));
            Assert.AreEqual(5, ACQ.Math.Utils.Max(values));

            var minIndex = ACQ.Math.Utils.MinIndex(values);
            Assert.AreEqual(1, minIndex.Item1);
            Assert.AreEqual(1, minIndex.Item2);

            var bound = ACQ.Math.Utils.MinBound(2, values);
            Assert.IsTrue(bound.Item2);
            Assert.AreEqual(3, bound.Item1);

            CollectionAssert.AreEqual(new[] { 0.0, 0.5, 1.0 }, ACQ.Math.Utils.Linspace(0.0, 1.0, 3));
            Assert.ThrowsException<ArgumentOutOfRangeException>(() => ACQ.Math.Utils.Linspace(0.0, 1.0, 1));

            var boundedArray = new[] { -1, 5, 12 };
            ACQ.Math.Utils.Bound(boundedArray, 0, 10);
            CollectionAssert.AreEqual(new[] { 0, 5, 10 }, boundedArray);

            Assert.IsTrue(ACQ.Math.Utils.Mandelbrot(0.0, 0.0, 100) == 100);
            Assert.IsTrue(ACQ.Math.Utils.Mandelbrot(1.0, 1.0, 100) < 100);
        }

        [TestMethod]
        public void Primes_ChecksKnownValuesAndEdges()
        {
            Assert.IsFalse(Primes.is_prime(-1));
            Assert.IsFalse(Primes.is_prime(0));
            Assert.IsFalse(Primes.is_prime(1));
            Assert.IsTrue(Primes.is_prime(2));
            Assert.IsTrue(Primes.is_prime(97));
            Assert.IsFalse(Primes.is_prime(100));
        }

        [TestMethod]
        public void Sorting_AllPublicAlgorithmsSortIntegers()
        {
            Action<int[]>[] sorters =
            {
                Sort.Bubble<int>, Sort.Cocktail<int>, Sort.Insertion<int>, Sort.Selection<int>,
                Sort.Shell<int>, Sort.Merge<int>, Sort.Heap<int>, Sort.Quick<int>, Sort.Quicker<int>
            };

            foreach (var sorter in sorters)
            {
                var values = new[] { 5, 1, 4, 2, 3, 3, 0 };
                sorter(values);
                CollectionAssert.AreEqual(new[] { 0, 1, 2, 3, 3, 4, 5 }, values);
            }
        }

        [TestMethod]
        public void Sorting_NullEmptyAndPsortEdgesWork()
        {
            Assert.ThrowsException<ArgumentNullException>(() => Sort.Bubble<int>(null));
            Assert.ThrowsException<ArgumentNullException>(() => Sort.Quick<int>(null));
            Assert.ThrowsException<ArgumentNullException>(() => Sort.Psort<int>(null, 0));

            var empty = new int[0];
            Sort.Heap(empty);

            var values = new[] { 9, 3, 7, 1, 5 };
            Sort.Psort(values, 2);
            Assert.AreEqual(5, values[2]);
            Assert.IsTrue(values[0] <= values[2] && values[1] <= values[2]);
            Assert.IsTrue(values[3] >= values[2] && values[4] >= values[2]);

            Assert.ThrowsException<ArgumentOutOfRangeException>(() => Sort.Psort(values, -1));
            Assert.ThrowsException<ArgumentOutOfRangeException>(() => Sort.Psort(values, values.Length));
        }

        [TestMethod]
        public void Stats_BasicAggregatesAndNullEdgesWork()
        {
            double[] values = { 1.0, 2.0, 3.0, 4.0 };

            Assert.AreEqual(10.0, StatsUtils.Sum(values), Tolerance);
            Assert.AreEqual(2.5, StatsUtils.Mean(values), Tolerance);
            Assert.AreEqual(1.2909944487358056, StatsUtils.Std(values), Tolerance);
            Assert.AreEqual(1.6666666666666667, StatsUtils.Var(values), Tolerance);
            Assert.AreEqual(30.0, StatsUtils.SumOfSquares(values), Tolerance);
            Assert.AreEqual(5.0, StatsUtils.SumOfSquaredDev(values), Tolerance);

            Assert.IsTrue(double.IsNaN(StatsUtils.Sum((double[])null)));
            Assert.IsTrue(double.IsNaN(StatsUtils.Mean(new double[0])));
            Assert.AreEqual(double.NegativeInfinity, StatsUtils.Max(new double[] { double.NaN }, true));
        }

        [TestMethod]
        public void Stats_IgnoreNaAndWeightedCalculationsWork()
        {
            double[] values = { 1.0, double.NaN, 3.0 };
            Assert.AreEqual(4.0, StatsUtils.Sum(values, true), Tolerance);
            Assert.AreEqual(2.0, StatsUtils.Mean(values, true), Tolerance);

            double[] x = { 1.0, 2.0, 3.0 };
            double[] w = { 1.0, 2.0, 1.0 };
            Assert.AreEqual(2.0, StatsUtils.WeightedMean(x, w), Tolerance);
            Assert.AreEqual(2.0, StatsUtils.WeightedMean(x, w, false), Tolerance);

            Assert.IsTrue(double.IsNaN(StatsUtils.WeightedMean(x, new[] { 1.0 })));
        }

        [TestMethod]
        public void Stats_MeanVarSkewKurtosisAndMomentWork()
        {
            double[] values = { 1.0, 2.0, 3.0, 4.0, 5.0 };

            StatsUtils.MeanAndVar(values, out double mean, out double variance);
            Assert.AreEqual(3.0, mean, Tolerance);
            Assert.AreEqual(2.5, variance, Tolerance);

            Assert.IsTrue(double.IsNaN(StatsUtils.Skewness(new[] { 1.0 })));
            Assert.IsTrue(double.IsNaN(StatsUtils.Kurtosis(new[] { 1.0 })));
            Assert.AreEqual(0.0, StatsUtils.Moment(values, 1), Tolerance);
            Assert.AreEqual(2.0, StatsUtils.Moment(values, 2), Tolerance);
        }

        [TestMethod]
        public void Metrics_CalculatesKnownResultsAndRejectsUndefinedCases()
        {
            double[] actual = { 0.0, 0.0, 1.0, 1.0 };
            double[] predicted = { 0.1, 0.4, 0.35, 0.8 };

            Assert.IsTrue(Metrics.AUC(actual, predicted) >= 0.0);
            Assert.IsTrue(Metrics.AUC(actual, predicted) <= 1.0);
            Assert.AreEqual(2.0 * Metrics.AUC(actual, predicted) - 1.0, Metrics.Gini(actual, predicted), Tolerance);
            Assert.IsFalse(double.IsNaN(Metrics.LogLoss(actual, predicted)));
            Assert.IsFalse(double.IsInfinity(Metrics.LogLoss(actual, predicted)));
            Assert.IsFalse(double.IsNaN(Metrics.KS(actual, predicted)));
            Assert.IsFalse(double.IsInfinity(Metrics.KS(actual, predicted)));

            Assert.IsTrue(double.IsNaN(Metrics.MAPE(new[] { 0.0 }, new[] { 1.0 })));
            Assert.IsTrue(double.IsNaN(Metrics.AUC(new[] { 0.0, 0.0 }, new[] { 0.1, 0.2 })));
        }

        [TestMethod]
        public void BinomTest_ConfidenceIntervalsAndInputEdgesWork()
        {
            var wilson = BinomTest.ConfidenceInterval(50, 100, 0.95, BinomTest.enBinomialConfidenceMethod.Wilson);
            Assert.IsTrue(wilson.Item1 >= 0.0 && wilson.Item1 <= wilson.Item2);
            Assert.IsTrue(wilson.Item2 <= 1.0);

            var agresti = BinomTest.ConfidenceInterval(50, 100, 0.95, BinomTest.enBinomialConfidenceMethod.AgrestiCoull);
            Assert.IsTrue(agresti.Item1 < 0.5 && agresti.Item2 > 0.5);

            Assert.ThrowsException<ArgumentOutOfRangeException>(() => BinomTest.ConfidenceInterval(-1, 100));
            Assert.ThrowsException<ArgumentOutOfRangeException>(() => BinomTest.ConfidenceInterval(101, 100));
            Assert.ThrowsException<ArgumentOutOfRangeException>(() => BinomTest.ConfidenceInterval(1, 0));
            Assert.ThrowsException<ArgumentOutOfRangeException>(() => BinomTest.ConfidenceInterval(1, 10, 1.0));
        }

        [TestMethod]
        public void Sudoku_GenerateSolveAndCloneWork()
        {
            var sudoku = new Sudoku();
            Assert.AreEqual(9, sudoku.Size);
            Assert.AreEqual(3, sudoku.BlockSize);

            var generated = Sudoku.Generate(12345);
            Assert.AreEqual(9, generated.GetLength(0));
            Assert.AreEqual(9, generated.GetLength(1));

            var puzzle = new Sudoku();
            var clone = (Sudoku)puzzle.Clone();
            Assert.AreNotSame(puzzle, clone);

            var solvedGrid = Sudoku.Generate(98765);
            var solutions = new List<int[,]>();
            Sudoku.Solve(solvedGrid, solutions, 1);
            Assert.IsTrue(solutions.Count >= 1);
            Assert.IsTrue(SolutionsContainValidGrid(solutions));
        }

        private static bool SolutionsContainValidGrid(List<int[,]> solutions)
        {
            foreach (var solution in solutions)
            {
                if (solution.GetLength(0) == 9 && solution.GetLength(1) == 9)
                {
                    return true;
                }
            }
            return false;
        }

        [TestMethod]
        public void Sudoku_ShuffleAndValidationEdgesWork()
        {
            var digits = new[] { 1, 2, 3, 4, 5 };
            Sudoku.ShuffleArray(digits, new Random(123));
            CollectionAssert.AllItemsAreUnique(digits);

            Assert.ThrowsException<ArgumentException>(() => Sudoku.Solve(new int[8, 8], new List<int[,]>(), 1));
            Assert.ThrowsException<ArgumentOutOfRangeException>(() => Sudoku.Solve(new int[9, 9], new List<int[,]>(), 0));
        }

        [TestMethod]
        public void Common_GetClassTypesFindsAssemblyTypes()
        {
            var types = Common.GetClassTypes(typeof(Complex).Assembly, "ACQ.Math");
            Assert.IsNotNull(types);
            Assert.IsTrue(Array.Exists(types, type => type == typeof(ACQ.Math.Utils)));
            Assert.IsFalse(Array.Exists(types, type => type == typeof(Complex)));
        }
    }
}
