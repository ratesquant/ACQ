using System;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using ACQ.Math.Roots;
using ACQ.Math.Optimization;

namespace ACQ.Test
{
    [TestClass]
    public sealed class RootsOptimizationTests
    {
        private const double Tolerance = 1e-6;

        [TestMethod]
        public void Root_AllAlgorithmsFindQuadraticRoot()
        {
            RootAlgorithm[] algorithms =
            {
                RootAlgorithm.Bisection,
                RootAlgorithm.FalsePosition,
                RootAlgorithm.Brent,
                RootAlgorithm.Secant,
                RootAlgorithm.Ridders,
                RootAlgorithm.Steffenson
            };

            foreach (var algorithm in algorithms)
            {
                var result = Root.Find(x => x * x - 2.0, 1.0, 2.0, algorithm);
                Assert.AreEqual(System.Math.Sqrt(2.0), result.Root, 1e-5,
                    "Root algorithm failed: {0}", algorithm);
                Assert.IsTrue(System.Math.Abs(result.Residual) < 1e-4);
            }
        }

        [TestMethod]
        public void Root_DefaultFindAndIterationResultsWork()
        {
            double root = Root.Find(x => x - 3.0, 0.0, 5.0);
            Assert.AreEqual(3.0, root, Tolerance);

            var result = new IterationResults(5, 2.0, 4.0, 3.0, 0.0);
            Assert.AreEqual(5, result.Iterations);
            Assert.AreEqual(2.0, result.LeftBracket);
            Assert.AreEqual(4.0, result.RightBracket);
            Assert.AreEqual(3.0, result.Root);
            Assert.AreEqual(0.0, result.Residual);
        }

        [TestMethod]
        public void Root_UnbracketedAndExactEndpointCasesWork()
        {
            Assert.ThrowsException<Exception>(() =>
                Root.Find(x => x * x + 1.0, -2.0, 2.0, RootAlgorithm.Bisection));

            var result = Root.Find(x => x - 2.0, 2.0, 5.0, RootAlgorithm.Brent);
            Assert.AreEqual(2.0, result.Root, Tolerance);

            Assert.ThrowsException<ArgumentException>(() =>
                new Secant(1e-8, -1e-6, ConvergenceTest.Delta, 100));
            Assert.ThrowsException<ArgumentException>(() =>
                new Secant(-1e-8, 1e-6, ConvergenceTest.Delta, 100));
            Assert.ThrowsException<ArgumentException>(() =>
                new Secant(1e-8, 1e-6, ConvergenceTest.Delta, -1));
        }

        [TestMethod]
        public void Root_SecantAndSteffensonNullAndZeroBracketEdgesWork()
        {
            var secant = new Secant();
            Assert.ThrowsException<ArgumentNullException>(() => secant.Solve(null, 0.0, 1.0));
            Assert.ThrowsException<ArgumentException>(() => secant.Solve(x => x - 1.0, 1.0, 1.0));

            var steffenson = new Steffenson();
            Assert.ThrowsException<ArgumentNullException>(() => steffenson.Solve(null, 0.0, 1.0));
            Assert.ThrowsException<ArgumentException>(() => steffenson.Solve(x => x - 1.0, 1.0, 1.0));
        }

        [TestMethod]
        public void Root_SolveSimpleAndConvergenceModesWork()
        {
            foreach (ConvergenceTest mode in Enum.GetValues(typeof(ConvergenceTest)))
            {
                var bisection = new Bisection(1e-10, 1e-10, mode, 100);
                double root = bisection.SolveSimple(x => x - 0.25, 0.0, 1.0);
                Assert.AreEqual(0.25, root, 1e-7, "Mode: {0}", mode);
            }
        }

        [TestMethod]
        public void NelderMead_MinimizesQuadraticInOneAndTwoDimensions()
        {
            var oneDimensional = new NelderMead();
            var one = oneDimensional.FindMinimum(new[] { 2.0 }, x => (x[0] - 3.0) * (x[0] - 3.0));
            Assert.AreEqual(3.0, one.Result[0], 0.2);
            Assert.AreEqual(0.0, one.ObjectiveValue, 0.05);
            Assert.IsTrue(one.Iterations > 0);

            var twoDimensional = new NelderMead(true);
            var two = twoDimensional.FindMinimum(new[] { 2.0, -2.0 },
                x => (x[0] - 1.0) * (x[0] - 1.0) + (x[1] + 2.0) * (x[1] + 2.0));
            Assert.AreEqual(1.0, two.Result[0], 1e-3);
            Assert.AreEqual(-2.0, two.Result[1], 1e-3);
        }

        [TestMethod]
        public void NelderMead_RosenbrockReachesOneOne()
        {
            var nelderMead = new NelderMead(true);
            var result = nelderMead.FindMinimum(
                new[] { -1.2, 1.0 },
                x => 100.0 * (x[1] - x[0] * x[0]) * (x[1] - x[0] * x[0])
                   + (1.0 - x[0]) * (1.0 - x[0]));

            Assert.AreEqual(1.0, result.Result[0], 1e-2);
            Assert.AreEqual(1.0, result.Result[1], 1e-2);
            Assert.AreEqual(0.0, result.ObjectiveValue, 1e-4);
        }

        [TestMethod]
        public void NelderMead_EdgeValidationAndExImplementationWork()
        {
            var nelder = new NelderMead();
            Assert.ThrowsException<ArgumentNullException>(() => nelder.FindMinimum(null, x => 0.0));
            Assert.ThrowsException<ArgumentNullException>(() => nelder.FindMinimum(new[] { 1.0 }, null));
            Assert.ThrowsException<ArgumentException>(() => nelder.FindMinimum(new double[0], x => 0.0));

            Assert.ThrowsException<ArgumentNullException>(() => nelder.FindMinimumEx(null, x => 0.0));
            Assert.ThrowsException<ArgumentException>(() => nelder.FindMinimumEx(new double[0], x => 0.0));

            var result = nelder.FindMinimumEx(new[] { 1.0 }, x => (x[0] - 2.0) * (x[0] - 2.0));
            Assert.AreEqual(2.0, result[0], 0.1);
        }

        [TestMethod]
        public void Cobyla_UnconstrainedAndConstructorEdgesWork()
        {
            Assert.ThrowsException<ArgumentOutOfRangeException>(() => new ACQ.Math.Optimization.Cobyla(0, 0,
                (int n, int m, double[] x, out double f, double[] con) => { f = 0.0; }));
            Assert.ThrowsException<ArgumentOutOfRangeException>(() => new ACQ.Math.Optimization.Cobyla(1, -1,
                (int n, int m, double[] x, out double f, double[] con) => { f = 0.0; }));
            Assert.ThrowsException<ArgumentNullException>(() => new ACQ.Math.Optimization.Cobyla(1, 0, null));

            var cobyla = new ACQ.Math.Optimization.Cobyla(1, 0,
                (int n, int m, double[] x, out double f, double[] con) =>
                {
                    f = (x[0] - 1.0) * (x[0] - 1.0);
                });
            cobyla.MaximumFunctionCalls = 1000;

            var summary = cobyla.FindMinimum(new[] { 0.0 });
            Assert.IsNotNull(summary.X);
            Assert.AreEqual(1, summary.X.Length);
            Assert.AreEqual(1.0, summary.X[0], 1e-2);
            Assert.IsTrue(summary.Evals > 0);

            Assert.ThrowsException<ArgumentOutOfRangeException>(() => { cobyla.MaximumFunctionCalls = 0; });
            Assert.ThrowsException<ArgumentOutOfRangeException>(() => { cobyla.InitialTrustRegionRadius = 0.0; });
            Assert.ThrowsException<ArgumentOutOfRangeException>(() => { cobyla.FinalTrustRegionRadius = 0.0; });
            cobyla.InitialTrustRegionRadius = 0.25;
            cobyla.FinalTrustRegionRadius = 1e-5;
            Assert.AreEqual(0.25, cobyla.InitialTrustRegionRadius);
            Assert.AreEqual(1e-5, cobyla.FinalTrustRegionRadius);

            cobyla.InitialTrustRegionRadius = 0.5;
            cobyla.FinalTrustRegionRadius = 1e-6;
            Assert.ThrowsException<ArgumentNullException>(() => cobyla.FindMinimum(null));
            Assert.ThrowsException<ArgumentException>(() => cobyla.FindMinimum(new[] { 0.0, 1.0 }));
        }

        [TestMethod]
        public void Cobyla_RosenbrockReachesOneOne()
        {
            var cobyla = new ACQ.Math.Optimization.Cobyla(2, 0,
                (int n, int m, double[] x, out double f, double[] con) =>
                {
                    f = 100.0 * (x[1] - x[0] * x[0]) * (x[1] - x[0] * x[0])
                      + (1.0 - x[0]) * (1.0 - x[0]);
                });
            cobyla.InitialTrustRegionRadius = 1.0;
            cobyla.FinalTrustRegionRadius = 1e-8;
            cobyla.MaximumFunctionCalls = 5000;

            var summary = cobyla.FindMinimum(new[] { 0.0, 0.0 });

            Assert.AreEqual(1.0, summary.X[0], 0.04);
            Assert.AreEqual(1.0, summary.X[1], 0.08);
            Assert.AreEqual(0.0, summary.F, 2e-3);
            Assert.IsTrue(summary.Evals > 0);
        }

        [TestMethod]
        public void Cobyla_EvaluationCountDoesNotIncludeExtraCallback()
        {
            int evaluations = 0;
            var cobyla = new ACQ.Math.Optimization.Cobyla(1, 0,
                (int n, int m, double[] x, out double f, double[] con) =>
                {
                    evaluations++;
                    f = (x[0] - 1.0) * (x[0] - 1.0);
                });
            cobyla.MaximumFunctionCalls = 100;

            var summary = cobyla.FindMinimum(new[] { 0.0 });

            Assert.AreEqual(evaluations, summary.Evals);
        }

        [TestMethod]
        public void Cobyla_ConstraintMinimizationWorks()
        {
            var cobyla = new ACQ.Math.Optimization.Cobyla(1, 1,
                (int n, int m, double[] x, out double f, double[] con) =>
                {
                    f = x[0] * x[0];
                    con[0] = x[0] - 1.0;
                });
            cobyla.MaximumFunctionCalls = 1000;

            var summary = cobyla.FindMinimum(new[] { 2.0 });
            Assert.AreEqual(1.0, summary.X[0], 2e-2);
        }

        [TestMethod]
        public void OptimizationResultAndIterationEventArgsExposeValues()
        {
            var result = new OptimizationResult(12, new[] { 1.0, 2.0 }, 3.5);
            Assert.AreEqual(12, result.Iterations);
            Assert.AreEqual(3.5, result.ObjectiveValue);
            CollectionAssert.AreEqual(new[] { 1.0, 2.0 }, result.Result);

            var args = new IterationEventArgs(7);
            Assert.AreEqual(7, args.Iteration);
        }
    }
}
