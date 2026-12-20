using System;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using ACQ.Math;

namespace ACQ.Test
{
    [TestClass]
    public sealed class SpecialFunctionTests
    {
        private const double Tolerance = 1e-8;

        [TestMethod]
        public void GammaAndFactorialLikeFunctionsWork()
        {
            Assert.AreEqual(24.0, Special.gamma(5.0), Tolerance);
            Assert.AreEqual(24.0, Special.fac(4.0), Tolerance);
            Assert.IsTrue(double.IsNaN(Special.fac(-1.0)));
            Assert.IsTrue(double.IsInfinity(Special.gamma(0.0)));
            Assert.IsTrue(double.IsNaN(Special.gamma(double.NaN)));

            int sign;
            double logGamma = Special.lgam(5.0, out sign);
            Assert.AreEqual(1, sign);
            Assert.AreEqual(System.Math.Log(24.0), logGamma, Tolerance);
        }

        [TestMethod]
        public void IncompleteGammaAndDistributionFunctionsWork()
        {
            Assert.AreEqual(0.0, Special.igam(2.0, 0.0), Tolerance);
            Assert.AreEqual(1.0, Special.igamc(2.0, 0.0), Tolerance);
            Assert.AreEqual(1.0, Special.poisson(0, 0.0), Tolerance);
            Assert.AreEqual(0.0, Special.poisson(-1, 1.0), Tolerance);

            Assert.AreEqual(0.0, Special.gdtr(1.0, 1.0, -1.0), Tolerance);
            AssertFinite(Special.gdtr(1.0, 2.0, 1.0));
            Assert.AreEqual(0.0, Special.gdtrc(1.0, 1.0, -1.0), Tolerance);
        }

        [TestMethod]
        public void NormalFunctionsAndInverseWork()
        {
            Assert.AreEqual(0.5, Special.NormalCdf(0.0), Tolerance);
            Assert.AreEqual(SQT2PI(), Special.NormalPdf(0.0), Tolerance);
            Assert.AreEqual(0.0, Special.InverseNormalCdf(0.5), Tolerance);
            Assert.AreEqual(double.NegativeInfinity, Special.InverseNormalCdf(0.0));
            Assert.AreEqual(double.PositiveInfinity, Special.InverseNormalCdf(1.0));
            Assert.AreEqual(double.NaN, Special.InverseNormalCdf(double.NaN));

            Assert.AreEqual(0.0, Special.erf(0.0), Tolerance);
            Assert.AreEqual(1.0, Special.erfc(0.0), Tolerance);
            Assert.AreEqual(-0.842700792949715, Special.erf(-1.0), 1e-6);
            Assert.AreEqual(0.842700792949715, Special.erf(1.0), 1e-6);
        }

        [TestMethod]
        public void BeasleySpringerNormalInverseMatchesKnownCases()
        {
            Assert.AreEqual(double.NegativeInfinity, Special.InverseNormalCdfBSM(0.0));
            Assert.AreEqual(double.PositiveInfinity, Special.InverseNormalCdfBSM(1.0));
            Assert.AreEqual(double.NaN, Special.InverseNormalCdfBSM(-0.1));
            Assert.AreEqual(double.NaN, Special.InverseNormalCdfBSM(1.1));

            double inverse = Special.InverseNormalCdfBSM(0.975);
            Assert.IsTrue(inverse > 1.9 && inverse < 2.0);
            Assert.AreEqual(0.0, Special.InverseNormalCdfBSM(0.5), 1e-6);
        }

        [TestMethod]
        public void BivariateNormalAndCorrelationWork()
        {
            Assert.AreEqual(0.25, Special.BVND(0.0, 0.0, 0.0), 1e-6);
            AssertFinite(Special.CBND(0.0, 0.0, 0.0));

            AssertFinite(Special.BVND(1.0, 1.0, 0.5));
            AssertFinite(Special.BVND(-1.0, 1.0, -0.5));
        }

        [TestMethod]
        public void IncompleteBetaAndContinuedFractionsWork()
        {
            Assert.AreEqual(0.0, Special.incbet(2.0, 3.0, 0.0), Tolerance);
            Assert.AreEqual(1.0, Special.incbet(2.0, 3.0, 1.0), Tolerance);
            Assert.AreEqual(double.NaN, Special.incbet(0.0, 3.0, 0.5));
            Assert.AreEqual(double.NaN, Special.incbet(2.0, 3.0, -0.1));

            double beta = Special.incbet(2.0, 3.0, 0.5);
            Assert.IsTrue(beta > 0.0 && beta < 1.0);

            AssertFinite(Special.incbcf(2.0, 3.0, 0.5));
            AssertFinite(Special.incbd(2.0, 3.0, 0.5));
        }

        private static void AssertFinite(double value)
        {
            Assert.IsFalse(double.IsNaN(value));
            Assert.IsFalse(double.IsInfinity(value));
        }

        private static double SQT2PI()
        {
            return 1.0 / System.Math.Sqrt(2.0 * System.Math.PI);
        }
    }
}
