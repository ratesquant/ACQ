using System;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using ACQ.Math.Interpolation;

namespace ACQ.Test
{
    [TestClass]
    public class InterpolationTests
    {
        private static readonly double[] X = { 0.0, 1.0, 2.0, 3.0, 4.0 };
        private static readonly double[] Y = { 0.0, 1.0, 0.0, -1.0, 0.0 };
        private const double Tolerance = 1e-8;

        private static void AssertNodeValues(InterpolationInterface interpolator)
        {
            for (int i = 0; i < X.Length; i++)
            {
                Assert.AreEqual(Y[i], interpolator.Eval(X[i]), Tolerance,
                    "Interpolation failed at node {0}.", i);
            }
        }

        [TestMethod]
        public void OneDimensionalInterpolatorsPassThroughNodes()
        {
            AssertNodeValues(new LinearInterpolation(X, Y));
            AssertNodeValues(new QuadraticInterpolation(X, Y));
            AssertNodeValues(new CubicInterpolation(X, Y));
            AssertNodeValues(new AkimaInterpolation(X, Y));
            AssertNodeValues(new AkimaPeriodicInterpolation(X, Y));
            AssertNodeValues(new HermiteInterpolation(X, Y));
            AssertNodeValues(new HermiteQSInterpolation(X, Y));
            AssertNodeValues(new SteffenInterpolation(X, Y));
            AssertNodeValues(new SteffenSoftInterpolation(X, Y));
            AssertNodeValues(new ExpTensionInterpolation(X, Y));
            AssertNodeValues(new ExpTensionInterpolation(X, Y, 1.0));
            AssertNodeValues(new RbfInterpolation1D(X, Y, enRadialBasisFunction.Multiquadrics));
        }

        [TestMethod]
        public void PiecewiseInterpolatorsReturnExpectedValues()
        {
            Assert.AreEqual(0.0, InterpolationFactory.GetInterpolator("Nearest", X, Y).Eval(0.25), Tolerance);
            Assert.AreEqual(1.0, InterpolationFactory.GetInterpolator("Forward", X, Y).Eval(0.5), Tolerance);
            Assert.AreEqual(0.0, InterpolationFactory.GetInterpolator("Backward", X, Y).Eval(0.5), Tolerance);
        }

        [TestMethod]
        public void PeriodicCubicInterpolationWrapsAndContinuityMatches()
        {
            var spline = new CubicPeriodicInterpolation(X, Y);

            AssertNodeValues(spline);
            Assert.AreEqual(spline.Eval(-1.0), spline.Eval(3.0), Tolerance);
            Assert.AreEqual(spline.Eval(5.0), spline.Eval(1.0), Tolerance);
            Assert.AreEqual(spline.EvalDeriv(X[0]), spline.EvalDeriv(X[X.Length - 1]), Tolerance);
        }

        [TestMethod]
        public void ExpTensionInterpolationAcceptsTensionArray()
        {
            double[] tension = { 0.5, 0.5, 0.5, 0.5 };
            AssertNodeValues(new ExpTensionInterpolation(X, Y, tension));
        }

        [TestMethod]
        public void InterpolationBaseRejectsInvalidData()
        {
            Assert.ThrowsException<ArgumentException>(() => new LinearInterpolation(new[] { 0.0, 0.0 }, Y));
            Assert.ThrowsException<ArgumentException>(() => new LinearInterpolation(new[] { 0.0, Double.NaN }, Y));
            Assert.ThrowsException<ArgumentException>(() => new LinearInterpolation(new[] { 0.0 }, Y));
        }

        [TestMethod]
        public void InterpolationFactoriesCreateInterpolators()
        {
            Assert.IsInstanceOfType(InterpolationFactory.GetInterpolator("Linear", X, Y), typeof(LinearInterpolation));
            Assert.IsInstanceOfType(InterpolationFactory.GetInterpolator("Cubic", X, Y), typeof(CubicInterpolation));
            Assert.IsInstanceOfType(InterpolationFactory.GetInterpolator("Hermite", X, Y), typeof(HermiteInterpolation));
        }

        [TestMethod]
        public void TwoDimensionalInterpolatorsPassThroughPlaneNodes()
        {
            double[] x1 = { 0.0, 1.0, 2.0 };
            double[] x2 = { 0.0, 1.0, 2.0 };
            double[,] values =
            {
                { 0.0, 1.0, 2.0 },
                { 1.0, 2.0, 3.0 },
                { 2.0, 3.0, 4.0 }
            };

            InterpolationInterface2D[] interpolators =
            {
                new BiLinearInterpolation(x1, x2, values),
                new BiCubicTestInterpolation(x1, x2, values),
                new BiCubicInterpolation(x1, x2, values),
                new BiHermiteInterpolation(x1, x2, values),
                new BiAkimaInterpolation(x1, x2, values),
                new BisteffenInterpolation(x1, x2, values),
                new BiSteffenSoftInterpolation(x1, x2, values)
            };

            foreach (var interpolator in interpolators)
            {
                for (int i = 0; i < x1.Length; i++)
                {
                    for (int j = 0; j < x2.Length; j++)
                    {
                        Assert.AreEqual(x1[i] + x2[j], interpolator.Eval(x1[i], x2[j]), Tolerance);
                    }
                }
            }
        }

        [TestMethod]
        public void TwoDimensionalInterpolatorsEvaluateBilinearMidpoint()
        {
            double[] x1 = { 0.0, 1.0, 2.0 };
            double[] x2 = { 0.0, 1.0, 2.0 };
            double[,] values =
            {
                { 0.0, 1.0, 2.0 },
                { 1.0, 2.0, 3.0 },
                { 2.0, 3.0, 4.0 }
            };

            Assert.AreEqual(2.0,
                new BiLinearInterpolation(x1, x2, values).Eval(0.5, 1.5),
                Tolerance);
        }

        [TestMethod]
        public void TwoDimensionalBaseRejectsInvalidGrid()
        {
            Assert.ThrowsException<ArgumentException>(() =>
                new BiLinearInterpolation(
                    new[] { 0.0, 1.0 },
                    new[] { 0.0, 1.0 },
                    new[,] { { 0.0 }, { 1.0 } }));

            Assert.ThrowsException<ArgumentException>(() =>
                new BiLinearInterpolation(
                    new[] { 0.0, 0.0 },
                    new[] { 0.0, 1.0 },
                    new[,] { { 0.0, 1.0 }, { 1.0, 2.0 } }));
        }

        [TestMethod]
        public void RbfScaleMustBePositive()
        {
            Assert.ThrowsException<ArgumentOutOfRangeException>(() =>
                new RbfInterpolation1D(X, Y, enRadialBasisFunction.Multiquadrics, 0.0, 0.0));
        }

        [TestMethod]
        public void RadialBasisFunctionFactoryHandlesSupportedEnums()
        {
            enRadialBasisFunction[] functions =
            {
                enRadialBasisFunction.Linear,
                enRadialBasisFunction.Cubic,
                enRadialBasisFunction.Multiquadrics,
                enRadialBasisFunction.Gaussian,
                enRadialBasisFunction.Thinplate,
                enRadialBasisFunction.InverseQuadratic,
                enRadialBasisFunction.InverseMultiquadric
            };

            foreach (var function in functions)
            {
                Assert.IsNotNull(RadialBasisFunction.CreateRadialBasisFunction(function));
            }
        }
    }
}
