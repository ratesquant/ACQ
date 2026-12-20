using System;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using ACQ.Quant.Options;

namespace ACQ.Test
{
    [TestClass]
    public sealed class QuantOptionsTests
    {
        private const double Tolerance = 1e-6;

        [TestMethod]
        public void Black_PriceAndExpiryEdgesSatisfyParity()
        {
            double call = Black.Price(100.0, 100.0, 1.0, 0.05, 0.20, true);
            double put = Black.Price(100.0, 100.0, 1.0, 0.05, 0.20, false);

            Assert.IsTrue(call > 0.0);
            Assert.IsTrue(put > 0.0);
            Assert.AreEqual(0.0, call - put, Tolerance);

            Assert.AreEqual(10.0, Black.Price(110.0, 100.0, 0.0, 0.05, 0.20, true), Tolerance);
            Assert.AreEqual(10.0, Black.Price(100.0, 110.0, 0.0, 0.05, 0.20, false), Tolerance);
            Assert.IsTrue(double.IsNaN(Black.Price(-1.0, 100.0, 1.0, 0.05, 0.20, true)));
        }

        [TestMethod]
        public void Black_AllGreekMethodsReturnFiniteValues()
        {
            enOptionGreeks[] greeks =
            {
                enOptionGreeks.Price, enOptionGreeks.Delta, enOptionGreeks.Gamma,
                enOptionGreeks.Vega, enOptionGreeks.Vomma, enOptionGreeks.Vanna,
                enOptionGreeks.Rho, enOptionGreeks.Theta
            };

            foreach (var greek in greeks)
            {
                double value = Black.Greeks(greek, 100.0, 100.0, 1.0, 0.05, 0.20, true);
                Assert.IsFalse(double.IsNaN(value));
                Assert.IsFalse(double.IsInfinity(value));
            }

            Assert.AreEqual(Black.Delta(100.0, 100.0, 1.0, 0.05, 0.20, true),
                Black.Greeks(enOptionGreeks.Delta, 100.0, 100.0, 1.0, 0.05, 0.20, true), Tolerance);
        }

        [TestMethod]
        public void Black_ImpliedVolRecoversKnownVolatility()
        {
            double price = Black.Price(100.0, 100.0, 1.0, 0.05, 0.20, true);
            double implied = Black.ImpliedVol(100.0, 100.0, 1.0, 0.05, price, true);
            Assert.AreEqual(0.20, implied, 2e-3);
        }

        [TestMethod]
        public void BlackScholes_PutCallParityAndExpiryEdgesWork()
        {
            double call = BlackScholes.Price(100.0, 100.0, 1.0, 0.05, 0.02, 0.20, true);
            double put = BlackScholes.Price(100.0, 100.0, 1.0, 0.05, 0.02, 0.20, false);

            Assert.AreEqual(call - put,
                100.0 * System.Math.Exp(-0.02) - 100.0 * System.Math.Exp(-0.05), Tolerance);

            Assert.AreEqual(10.0, BlackScholes.Price(110.0, 100.0, 0.0, 0.05, 0.02, 0.20, true));
            Assert.AreEqual(10.0, BlackScholes.Price(100.0, 110.0, 0.0, 0.05, 0.02, 0.20, false));
            Assert.IsTrue(double.IsNaN(BlackScholes.Price(-1.0, 100.0, 1.0, 0.05, 0.02, 0.20, true)));
        }

        [TestMethod]
        public void BlackScholes_AllGreekMethodsReturnFiniteValues()
        {
            enOptionGreeks[] greeks =
            {
                enOptionGreeks.Price, enOptionGreeks.Delta, enOptionGreeks.Gamma,
                enOptionGreeks.Vega, enOptionGreeks.Vomma, enOptionGreeks.Vanna,
                enOptionGreeks.Rho, enOptionGreeks.Theta, enOptionGreeks.Charm,
                enOptionGreeks.Epsilon
            };

            foreach (var greek in greeks)
            {
                double value = BlackScholes.Greeks(greek, 100.0, 100.0, 1.0, 0.05, 0.02, 0.20, true);
                Assert.IsFalse(double.IsNaN(value));
                Assert.IsFalse(double.IsInfinity(value));
            }
        }

        [TestMethod]
        public void BlackScholes_ImpliedVolRecoversKnownVolatility()
        {
            double price = BlackScholes.Price(100.0, 100.0, 1.0, 0.05, 0.02, 0.20, true);
            double implied = BlackScholes.ImpliedVol(100.0, 100.0, 1.0, 0.05, 0.02, price, true);
            Assert.AreEqual(0.20, implied, 2e-3);
        }

        [TestMethod]
        public void Bachelier_PutCallParityAndExpiryEdgesWork()
        {
            double call = Bachelier.Price(100.0, 100.0, 1.0, 0.05, 0.20, true);
            double put = Bachelier.Price(100.0, 100.0, 1.0, 0.05, 0.20, false);

            Assert.AreEqual(call - put,
                System.Math.Exp(-0.05) * (100.0 - 100.0), Tolerance);

            Assert.AreEqual(10.0, Bachelier.Price(110.0, 100.0, 0.0, 0.05, 0.20, true), Tolerance);
            Assert.AreEqual(10.0, Bachelier.Price(100.0, 110.0, 0.0, 0.05, 0.20, false), Tolerance);
        }

        [TestMethod]
        public void Bachelier_AllGreekMethodsReturnFiniteValues()
        {
            enOptionGreeks[] greeks =
            {
                enOptionGreeks.Price, enOptionGreeks.Delta, enOptionGreeks.Gamma,
                enOptionGreeks.Vega, enOptionGreeks.Vomma, enOptionGreeks.Rho,
                enOptionGreeks.Theta, enOptionGreeks.Vanna
            };

            foreach (var greek in greeks)
            {
                double value = Bachelier.Greeks(greek, 100.0, 100.0, 1.0, 0.05, 0.20, true);
                Assert.IsFalse(double.IsNaN(value));
                Assert.IsFalse(double.IsInfinity(value));
            }
        }

        [TestMethod]
        public void Binomial_PriceExpiryZeroVolAndValidationWork()
        {
            Binomial.OptionPayoff call = (price, strike) => System.Math.Max(0.0, price - strike);

            double expiry = Binomial.Price(110.0, 100.0, 0.0, 0.05, 0.02, 0.20, call, false, 100);
            Assert.AreEqual(10.0, expiry, Tolerance);

            double zeroVol = Binomial.Price(100.0, 100.0, 1.0, 0.05, 0.02, 0.0, call, false, 100);
            Assert.AreEqual(System.Math.Max(0.0, 100.0 * System.Math.Exp(0.03) - 100.0), zeroVol, 1e-8);

            Assert.ThrowsException<ArgumentNullException>(() => Binomial.Price(100.0, 100.0, 1.0, 0.05, 0.02, 0.20, null));
            Assert.ThrowsException<ArgumentOutOfRangeException>(() => Binomial.Price(100.0, 100.0, -1.0, 0.05, 0.02, 0.20, call));
            Assert.ThrowsException<ArgumentOutOfRangeException>(() => Binomial.Price(100.0, 100.0, 1.0, 0.05, 0.02, -0.20, call));
            Assert.ThrowsException<ArgumentOutOfRangeException>(() => Binomial.Price(100.0, 100.0, 1.0, 0.05, 0.02, 0.20, call, false, 0));
        }

        [TestMethod]
        public void Binomial_EuropeanCallAndAmericanPutArePositive()
        {
            Binomial.OptionPayoff call = (price, strike) => System.Math.Max(0.0, price - strike);
            Binomial.OptionPayoff put = (price, strike) => System.Math.Max(0.0, strike - price);

            double europeanCall = Binomial.Price(100.0, 100.0, 1.0, 0.05, 0.02, 0.20, call, false, 256);
            double americanPut = Binomial.Price(100.0, 100.0, 1.0, 0.05, 0.02, 0.20, put, true, 256);

            Assert.IsTrue(europeanCall > 0.0);
            Assert.IsTrue(americanPut > 0.0);

            double priceGreek = Binomial.Greeks(enOptionGreeks.Price, 100.0, 100.0, 1.0, 0.05, 0.02, 0.20, call, false, 64);
            Assert.AreEqual(europeanCall, priceGreek, 2.0);
        }

        [TestMethod]
        public void BinomialAmerican_PriceAndGreekExpiryEdgesWork()
        {
            Assert.AreEqual(10.0, BinomialAmerican.Price(110.0, 100.0, 0.0, 0.05, 0.02, 0.20, true), Tolerance);
            Assert.AreEqual(10.0, BinomialAmerican.Price(100.0, 110.0, 0.0, 0.05, 0.02, 0.20, false), Tolerance);

            double call = BinomialAmerican.Price(100.0, 100.0, 1.0, 0.05, 0.02, 0.20, true, 128);
            Assert.IsTrue(call > 0.0);

            double priceGreek = BinomialAmerican.Greeks(enOptionGreeks.Price, 100.0, 100.0, 1.0, 0.05, 0.02, 0.20, true, 128);
            Assert.AreEqual(call, priceGreek, 1e-8);
        }

        [TestMethod]
        public void TrinomialAmerican_PriceAndGreekExpiryEdgesWork()
        {
            Assert.AreEqual(10.0, TrinomialAmerican.Price(110.0, 100.0, 0.0, 0.05, 0.02, 0.20, true), Tolerance);
            Assert.AreEqual(10.0, TrinomialAmerican.Price(100.0, 110.0, 0.0, 0.05, 0.02, 0.20, false), Tolerance);

            double call = TrinomialAmerican.Price(100.0, 100.0, 1.0, 0.05, 0.02, 0.20, true, 128);
            Assert.IsTrue(call > 0.0);

            double priceGreek = TrinomialAmerican.Greeks(enOptionGreeks.Price, 100.0, 100.0, 1.0, 0.05, 0.02, 0.20, true, 128);
            Assert.AreEqual(call, priceGreek, 1e-8);
        }

        [TestMethod]
        public void SABR_ParamsValidationPropertiesAndVolatilityWork()
        {
            var valid = new SABRParams(0.20, 0.5, -0.25, 0.4, true);
            Assert.IsTrue(valid.isValid);
            Assert.AreEqual(0.20, valid.Alpha);
            Assert.AreEqual(0.5, valid.Beta);
            Assert.AreEqual(-0.25, valid.Rho);
            Assert.AreEqual(0.4, valid.Nu);

            Assert.ThrowsException<ArgumentException>(() => new SABRParams(0.0, 0.5, 0.0, 0.4, true));
            Assert.ThrowsException<ArgumentException>(() => new SABRParams(0.2, 1.5, 0.0, 0.4, true));
            Assert.ThrowsException<ArgumentException>(() => new SABRParams(0.2, 0.5, 1.0, 0.4, true));
            Assert.ThrowsException<ArgumentException>(() => new SABRParams(0.2, 0.5, 0.0, -0.1, true));

            var invalid = new SABRParams(0.0, 0.5, 0.0, 0.4, false);
            Assert.IsFalse(invalid.isValid);
        }

        [TestMethod]
        public void SABR_BlackAndNormalVolAtEqualAndDifferentStrikesWork()
        {
            var paramsValid = new SABRParams(0.20, 0.5, -0.25, 0.4, true);

            double blackAtm = HaganSABR.BlackVol(100.0, 100.0, 1.0, paramsValid);
            double normalAtm = HaganSABR.NormalVol(100.0, 100.0, 1.0, paramsValid);
            Assert.IsTrue(blackAtm > 0.0);
            Assert.IsTrue(normalAtm > 0.0);

            Assert.IsTrue(HaganSABR.BlackVol(100.0, 110.0, 1.0, paramsValid) > 0.0);
            Assert.IsTrue(HaganSABR.NormalVol(100.0, 90.0, 1.0, paramsValid) > 0.0);

            Assert.IsTrue(double.IsNaN(HaganSABR.BlackVol(0.0, 100.0, 1.0, paramsValid)));
            Assert.IsTrue(double.IsNaN(HaganSABR.NormalVol(100.0, 0.0, 1.0, paramsValid)));
            Assert.IsTrue(double.IsNaN(HaganSABR.BlackVol(100.0, 100.0, 1.0, null)));
        }

        [TestMethod]
        public void SABR_PriceNormalAndBlackApproximationWork()
        {
            var paramsValid = new SABRParams(0.20, 0.5, -0.25, 0.4, true);

            double blackPrice = HaganSABR.Price(100.0, 100.0, 1.0, 0.05, paramsValid, true, false);
            double normalPrice = HaganSABR.Price(100.0, 100.0, 1.0, 0.05, paramsValid, true, true);

            Assert.IsTrue(blackPrice > 0.0);
            Assert.IsTrue(normalPrice > 0.0);
            Assert.IsTrue(double.IsNaN(HaganSABR.Price(100.0, 100.0, 1.0, 0.05, null, true)));
        }

        [TestMethod]
        public void BjerksundStensland_PriceExpiryPutCallAndGreeksWork()
        {
            Assert.AreEqual(10.0, BjerksundStensland.Price(110.0, 100.0, 0.0, 0.05, 0.02, 0.20, true), Tolerance);
            Assert.AreEqual(10.0, BjerksundStensland.Price(100.0, 110.0, 0.0, 0.05, 0.02, 0.20, false), Tolerance);

            double call = BjerksundStensland.Price(100.0, 100.0, 1.0, 0.05, 0.02, 0.20, true);
            double put = BjerksundStensland.Price(100.0, 100.0, 1.0, 0.05, 0.02, 0.20, false);
            Assert.IsTrue(call > 0.0);
            Assert.IsTrue(put > 0.0);

            double priceGreek = BjerksundStensland.Greeks(enOptionGreeks.Price, 100.0, 100.0, 1.0, 0.05, 0.02, 0.20, true);
            Assert.AreEqual(call, priceGreek, Tolerance);

            double delta = BjerksundStensland.Greeks(enOptionGreeks.Delta, 100.0, 100.0, 1.0, 0.05, 0.02, 0.20, true);
            Assert.IsFalse(double.IsNaN(delta));
        }

        [TestMethod]
        public void OptionUtils_ImpliedVolNullAndNumericalGreekEdgesWork()
        {
            Assert.ThrowsException<ArgumentNullException>(() => ACQ.Quant.Options.Utils.ImpliedVol(null, 1.0));
            Assert.IsTrue(double.IsNaN(ACQ.Quant.Options.Utils.ImpliedVol(x => -1.0, 1.0)));

            Assert.ThrowsException<ArgumentNullException>(() =>
                ACQ.Quant.Options.Utils.NumericalGreeks(null, enOptionGreeks.Delta, 100.0, 100.0, 1.0, 0.05, 0.02, 0.20));

            Utils.OptionPriceDelegate price = (underlying, strike, time, rate, dividend, sigma) =>
                100.0 + underlying + strike * 0.0 + time + rate + dividend + sigma;

            double delta = ACQ.Quant.Options.Utils.NumericalGreeks(price, enOptionGreeks.Delta, 100.0, 100.0, 1.0, 0.05, 0.02, 0.20);
            Assert.AreEqual(1.0, delta, 1e-8);
            Assert.IsTrue(double.IsNaN(ACQ.Quant.Options.Utils.NumericalGreeks(price, enOptionGreeks.Delta,
                -1.0, 100.0, 1.0, 0.05, 0.02, 0.20)));
        }
    }
}
