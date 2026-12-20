using System;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using ACQ.Math.Regression;

namespace ACQ.Test
{
    [TestClass]
    public sealed class RegressionTests
    {
        private const double Tolerance = 1e-6;

        [TestMethod]
        public void LinearRegression_OneDimensionalInterceptRecoversLine()
        {
            double[] x = { 0.0, 1.0, 2.0, 3.0, 4.0 };
            double[] y = { 1.0, 3.0, 5.0, 7.0, 9.0 };

            var regression = new LinearRegression(x, y, null, true);

            Assert.AreEqual(9.0, regression.Eval(4.0), Tolerance);
            Assert.AreEqual(5, (int)regression.Summary["n"]);
            Assert.AreEqual(1.0, regression.GetParam("intercept") >= 0.0 ? 1.0 : 0.0);
            Assert.AreEqual(1.0, regression.Summary["intercept"]);
        }

        [TestMethod]
        public void LinearRegression_OneDimensionalWithoutInterceptWorks()
        {
            double[] x = { 1.0, 2.0, 3.0 };
            double[] y = { 2.0, 4.0, 6.0 };

            var regression = new LinearRegression(x, y, null, false);
            Assert.AreEqual(10.0, regression.Eval(5.0), Tolerance);
            Assert.AreEqual(0.0, regression.Summary["intercept"]);
        }

        [TestMethod]
        public void LinearRegression_MultivariateInterceptRecoversCoefficients()
        {
            double[,] x =
            {
                { 0.0, 0.0 },
                { 1.0, 0.0 },
                { 0.0, 1.0 },
                { 1.0, 1.0 },
                { 2.0, 1.0 }
            };
            double[] y = { 3.0, 4.0, 5.0, 6.0, 7.0 };

            var regression = new LinearRegression(x, y, null, true);

            Assert.AreEqual(6.0, regression.Eval(1.0, 1.0), 1e-5);
        }

        [TestMethod]
        public void LinearRegression_WeightedAndValidationEdgesWork()
        {
            double[] x = { 1.0, 2.0, 3.0 };
            double[] y = { 2.0, 4.0, 6.0 };
            double[] weights = { 1.0, 2.0, 1.0 };

            var weighted = new LinearRegression(x, y, weights, false);
            Assert.AreEqual(8.0, weighted.Eval(4.0), 1e-4);

            Assert.ThrowsException<ArgumentException>(() => new LinearRegression((double[])null, y, null, true));
            Assert.ThrowsException<ArgumentException>(() => new LinearRegression(x, new[] { 1.0 }, null, true));
            Assert.ThrowsException<ArgumentException>(() => new LinearRegression(x, y, new[] { 1.0 }, true));
            Assert.ThrowsException<ArgumentException>(() => new LinearRegression(new[] { double.NaN, 1.0, 2.0 }, y, null, true));

            double[,] badX = { { 1.0 } };
            Assert.ThrowsException<ArgumentException>(() => new LinearRegression(badX, new[] { 1.0, 2.0 }, null, true));
        }

        [TestMethod]
        public void LinearRegression_EvalAndUnknownParamEdgesWork()
        {
            var regression = new LinearRegression(new[] { 1.0, 2.0 }, new[] { 2.0, 4.0 }, null, false);
            Assert.IsTrue(double.IsNaN(regression.Eval()));
            Assert.IsTrue(double.IsNaN(regression.Eval(1.0, 2.0)));
            Assert.IsTrue(double.IsNaN(regression.GetParam("unknown")));
            Assert.IsNotNull(regression.Summary);
        }

        [TestMethod]
        public void Lowess_SortsAndSmoothsKnownData()
        {
            double[] x = { 3.0, 1.0, 2.0, 4.0, 5.0 };
            double[] y = { 3.0, 1.0, 2.0, 4.0, 5.0 };

            var lowess = new Lowess(x, y, 2.0 / 3.0, 3, 0.0);

            Assert.AreEqual(1.0, lowess.Eval(1.0), 0.25);
            Assert.AreEqual(5.0, lowess.Eval(5.0), 0.25);
            Assert.IsFalse(double.IsNaN(lowess.Eval(3.0)));
            Assert.IsFalse(double.IsInfinity(lowess.Eval(3.0)));
        }

        [TestMethod]
        public void Lowess_DuplicateXAndValidationEdgesWork()
        {
            var duplicate = new Lowess(
                new[] { 0.0, 0.0, 1.0, 1.0, 2.0 },
                new[] { 0.0, 0.5, 1.0, 1.5, 2.0 });
            Assert.IsFalse(double.IsNaN(duplicate.Eval(1.0)));
            Assert.IsFalse(double.IsInfinity(duplicate.Eval(1.0)));

            Assert.ThrowsException<ArgumentNullException>(() => new Lowess(null, new[] { 1.0 }));
            Assert.ThrowsException<ArgumentException>(() => new Lowess(new[] { 1.0 }, new[] { 1.0, 2.0 }));
            Assert.ThrowsException<ArgumentException>(() => new Lowess(new[] { 1.0 }, new[] { 1.0 }));
            Assert.ThrowsException<ArgumentException>(() => new Lowess(new[] { 1.0, 2.0 }, new[] { 1.0, 2.0 }, -0.1));
            Assert.ThrowsException<ArgumentException>(() => new Lowess(new[] { 1.0, 2.0 }, new[] { 1.0, 2.0 }, 0.5, -1));
        }

        [TestMethod]
        public void Lars_ConstructorHandlesSimpleAndValidationInputs()
        {
            double[,] x =
            {
                { 0.0, 0.0 },
                { 1.0, 0.0 },
                { 0.0, 1.0 },
                { 1.0, 1.0 }
            };
            double[] y = { 1.0, 2.0, 2.0, 3.0 };

            var lars = new Lars(x, y);
            Assert.IsNotNull(lars);

            Assert.ThrowsException<ArgumentNullException>(() => new Lars(null, y));
        }

        [TestMethod]
        public void KernelRegression_CanBeConstructed()
        {
            var regression = new KernelRegression();
            Assert.IsNotNull(regression);
        }
    }
}
