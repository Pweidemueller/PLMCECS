#!/usr/bin/env python3
# env: lm_simulation_gpu

import argparse
import pandas as pd
import numpy as np
import h5py

import matplotlib.pyplot as plt

import torch
import pyro
import pyro.distributions as dist
from pyro.optim import Adam
from pyro.infer import SVI, config_enumerate, infer_discrete, Trace_ELBO
from pyro.infer.autoguide import AutoNormal, AutoHierarchicalNormalMessenger
from pyro.infer import MCMC, NUTS, Predictive
from pyro.nn import PyroModule

from modules.basic_variables import *


def softplus(x, k, beta, offset=0.0):
    return (
        k * torch.nn.functional.softplus(torch.tensor(x), beta=beta, threshold=20)
        + offset
    )


class LinearRegression(PyroModule):
    def __init__(self, X, n_genes, w_mean, w_sigma, prior="normal"):
        super().__init__()
        self.w_mean = w_mean
        self.w_sigma = w_sigma

        self.X = X
        self.n_features = X.shape[1]
        self.n_genes = n_genes
        if prior == "laplace":
            self.prior = dist.Laplace
        else:
            self.prior = dist.Normal

    def forward(self, data):
        w = pyro.sample(
            "context_weights",
            self.prior(self.w_mean, self.w_sigma)
            .expand([self.n_genes, self.n_features])
            .to_event(2),
        )
        mu = pyro.deterministic("mu", w @ self.X.T)
        sigma = pyro.sample(
            "sigma",
            dist.HalfNormal(torch.tensor([3.0]).to(device))
            .expand([self.n_genes])
            .to_event(1),
        )
        pyro.sample(
            "obs",
            dist.Normal(mu, sigma.reshape((self.n_genes, 1))).to_event(2),
            obs=data,
        )


# sigma is a softplus function of mu
class LinearRegressionVarSoftplus(PyroModule):
    def __init__(
        self,
        X,
        n_genes,
        w_mean,
        w_sigma,
        softplus_k,
        softplus_beta,
        softplus_offset=0.0,
        prior="normal",
    ):
        super().__init__()
        self.w_mean = w_mean
        self.w_sigma = w_sigma
        self.softplus_k = softplus_k
        self.softplus_beta = softplus_beta
        self.softplus_offset = softplus_offset

        self.X = X
        self.n_features = X.shape[1]
        self.n_genes = n_genes
        if prior == "laplace":
            self.prior = dist.Laplace
        else:
            self.prior = dist.Normal

    def forward(self, data):
        w = pyro.sample(
            "context_weights",
            self.prior(self.w_mean, self.w_sigma)
            .expand([self.n_genes, self.n_features])
            .to_event(2),
        )
        mu = pyro.deterministic("mu", w @ self.X.T)

        sigma = pyro.deterministic(
            "sigma",
            softplus(
                mu, self.softplus_k, self.softplus_beta, offset=self.softplus_offset
            ),
        )
        pyro.sample("obs", dist.Normal(mu, sigma).to_event(2), obs=data)


class LinearRegressionVarSoftplusLog(PyroModule):
    def __init__(
        self,
        X,
        n_genes,
        w_mean,
        w_sigma,
        softplus_k,
        softplus_beta,
        softplus_offset=0.0,
        prior="normal",
    ):
        super().__init__()
        self.w_mean = w_mean
        self.w_sigma = w_sigma
        self.softplus_k = softplus_k
        self.softplus_beta = softplus_beta
        self.softplus_offset = softplus_offset

        self.X = X
        self.n_features = X.shape[1]
        self.n_genes = n_genes
        if prior == "laplace":
            self.prior = dist.Laplace
        else:
            self.prior = dist.Normal

    def forward(self, data):
        w = pyro.sample(
            "context_weights",
            self.prior(self.w_mean, self.w_sigma)
            .expand([self.n_genes, self.n_features])
            .to_event(2),
        )
        matrxmult = w @ self.X.T
        matrxmult_clamped = 1 - matrxmult
        matrxmult_clamped = torch.clamp(
            matrxmult_clamped, min=1e-6
        )  # Clamping to ensure values aren't 0 or negative
        mu = pyro.deterministic("mu", -1 * torch.log2(matrxmult_clamped))

        # matrxmult_clamped = torch.clamp(matrxmult, min=None, max=0.999)
        # mu = pyro.deterministic("mu", -1 * torch.log2(1 - (matrxmult_clamped)))

        sigma = pyro.deterministic(
            "sigma",
            softplus(
                mu, self.softplus_k, self.softplus_beta, offset=self.softplus_offset
            ),
        )
        pyro.sample("obs", dist.Normal(mu, sigma).to_event(2), obs=data)


class LinearRegressionVarSoftplusLogTissSplit(PyroModule):
    def __init__(
        self,
        X_tiss,
        X_cd,
        n_genes,
        priors,
        softplus_k,
        softplus_beta,
        softplus_offset=0.0,
        prior="normal",
    ):
        super().__init__()
        self.priors = priors
        self.softplus_k = softplus_k
        self.softplus_beta = softplus_beta
        self.softplus_offset = softplus_offset

        self.X_tiss = X_tiss
        self.X_cd = X_cd
        self.n_features_tiss = X_tiss.shape[1]
        self.n_features_cd = X_cd.shape[1]
        self.n_genes = n_genes
        if prior == "laplace":
            self.prior = dist.Laplace
        else:
            self.prior = dist.Normal

    def forward(self, data):
        w_tiss = pyro.sample(
            "context_weights_tiss",
            self.prior(self.priors["w_mean_tiss"], self.priors["w_sigma_tiss"])
            .expand([self.n_genes, self.n_features_tiss])
            .to_event(2),
        )
        w_cd = pyro.sample(
            "context_weights_cd",
            self.prior(self.priors["w_mean_cd"], self.priors["w_sigma_cd"])
            .expand([self.n_genes, self.n_features_cd])
            .to_event(2),
        )
        matrxmult_tiss = w_tiss @ self.X_tiss.T
        matrxmult_cd = w_cd @ self.X_cd.T

        matrxmult = matrxmult_tiss + matrxmult_cd
        matrxmult_clamped = torch.clamp(matrxmult, min=None, max=0.999)
        mu = pyro.deterministic("mu", -1 * torch.log2(1 - (matrxmult_clamped)))

        sigma = pyro.deterministic(
            "sigma",
            softplus(
                mu, self.softplus_k, self.softplus_beta, offset=self.softplus_offset
            ),
        )
        pyro.sample("obs", dist.Normal(mu, sigma).to_event(2), obs=data)


class LinRegSoftMaxHierar(PyroModule):
    def __init__(
        self,
        device,
        X,
        n_genes,
        w_mean,
        w_sigma,
        softplus_k,
        softplus_beta,
        model_type="hierarchical",
    ):
        super().__init__()
        # parameters of normal prior
        self.w_mean = w_mean
        self.w_sigma = w_sigma
        # parameters of softplus function fitting mu-std relationship
        self.softplus_k = softplus_k
        self.softplus_beta = softplus_beta

        self.X = X
        self.n_cl = X.shape[0]
        self.n_features = X.shape[1]
        self.n_genes = n_genes
        self.loss_list = []

        self.guide = None
        self.mcmc = None
        self.fowardtype = model_type
        self.device = device

    def to_tensor(self, device="cpu"):
        self.w_mean = torch.tensor(np.array([self.w_mean]).astype("float32")).to(device)
        self.w_sigma = torch.tensor(np.array([self.w_sigma]).astype("float32")).to(
            device
        )
        self.softplus_k = torch.tensor(
            np.array([self.softplus_k]).astype("float32")
        ).to(device)
        self.X = torch.tensor(self.X.astype("float32")).to(device)

    def forward(self, data):

        if self.fowardtype == "hierarchical":
            # one plate per gene
            with pyro.plate("g", self.n_genes):
                # one plate per feature
                with pyro.plate("f", self.n_features):
                    # sample a mean (w0) and std (ws) for each gene -> that's as before
                    w0 = pyro.sample("w0", dist.Normal(0, self.w_sigma))
                    ws = pyro.sample(
                        "ws", dist.HalfNormal(torch.tensor([5.0]).to(self.device))
                    )
                    # one plate per cell line
                    # -> hier comes the hierarchy: per cell line the weight is sampled from
                    # a normal distribution with the parameters sampled above (on a per gene/per feature basis)
                    # basically even though we look for the effect (weight) of a feature onto essentiality of a gene
                    # we allow this to vary within each cell line to allow for more flexibility/cell line variance, even though cell lines might have the same feature
                    # but because the parameters normal distribution from which the cell line specific weight are sampled is determined by the gene-feature distributions
                    # the cell line variance is constrained by the effect of a feature onto a gene
                    with pyro.plate("cl", self.n_cl):
                        # reparameterisation trick replaces this, just cheaper to compute, but does the same thing
                        #                         wn = pyro.samples('w', dist.Normal(w0, ws))
                        w = pyro.sample(
                            "w",
                            dist.Normal(
                                torch.tensor([0.0]).to(self.device),
                                torch.tensor([1.0]).to(self.device),
                            ),
                        )
                wn = w * ws + w0
                # now we have a weight per cell line, per feature, per gene, but we need weights per feature, per gene
                # wn.shape == (cellline, feature, gene)
                # X.shape == (cellline, feature)
                # mu.shape == (cellline, gene)
                # "*" does elementwise multiplication
                # sum along the feature axis
                mu = pyro.deterministic("mu", (wn * self.X[:, :, None]).sum(1))
                sigma = pyro.deterministic(
                    "sigma",
                    self.softplus_k
                    * torch.nn.functional.softplus(
                        torch.tensor(mu), beta=self.softplus_beta, threshold=20
                    ),
                )

                pyro.sample("obs", dist.Normal(mu, sigma).to_event(2), obs=data)
                # one observation (lfc) per gene per cell line -> new plate needed
        #                 with pyro.plate('obsp', self.n_cl):
        #                     pyro.sample('obs', dist.Normal(mu , sigma), obs=data)
        elif self.fowardtype == "lm":
            w = pyro.sample(
                "w0",
                dist.Normal(self.w_mean, self.w_sigma)
                .expand([self.n_features, self.n_genes])
                .to_event(2),
            )
            mu = pyro.deterministic("mu", self.X @ w)
            #         mu_clamp = mu.clone()
            #         mu_clamp = torch.clamp(mu_clamp, min=-0.5, max=2.5)
            sigma = pyro.deterministic(
                "sigma",
                self.softplus_k
                * torch.nn.functional.softplus(
                    torch.tensor(mu), beta=self.softplus_beta, threshold=20
                ),
            )
            pyro.sample("obs", dist.Normal(mu, sigma).to_event(2), obs=data)

    def fit(
        self, data, n_steps=3000, lr=0.005, device="cpu", method="svi", guidetype="h"
    ):

        data = torch.tensor(data.astype("float32")).to(device)

        pyro.clear_param_store()

        if method == "svi":
            adam_params = {"lr": lr}
            # https://pytorch.org/docs/master/generated/torch.optim.Adam.html#torch.optim.Adam
            optimizer = Adam(adam_params)
            if guidetype == "h":
                self.guide = AutoHierarchicalNormalMessenger(self)
            elif guidetype == "n":
                self.guide = AutoNormal(self)

            # stochastic variational inference
            svi = SVI(self, self.guide, optimizer, loss=Trace_ELBO(num_particles=5))

            # do gradient steps
            for step in range(n_steps):
                loss = svi.step(data)
                self.loss_list.append(loss)
        elif method == "nuts":
            nuts_kernel = NUTS(self)
            self.mcmc = MCMC(nuts_kernel, num_samples=500)
            self.mcmc.run(data)


def run_model(
    device,
    data_matrix,
    features_matrix,
    w_mean,
    w_sigma,
    linear_softplus_coeffs={
        "softplus_k": None,
        "softplus_beta": None,
        "softplus_offset": None,
    },
    modelchoice="linear_softplus_log",
    prior="normal",
    n_steps=20000,
):
    pyro.clear_param_store()
    # seed the RNG for all devices (both CPU and CUDA)
    torch.manual_seed(42)
    n_genes = data_matrix.shape[0]

    if modelchoice == "linear_softplus_hierarchy":
        model = LinRegSoftMaxHierar(
            device,
            features_matrix,
            n_genes,
            w_mean,
            w_sigma,
            softplus_k=linear_softplus_coeffs["softplus_k"],
            softplus_beta=linear_softplus_coeffs["softplus_beta"],
        )
        model.to_tensor(device=device)
        model.fit(data_matrix.T, device=device, lr=0.001, n_steps=15000)
        guide = model.guide
        trace = Predictive(
            model,
            guide=guide,
            num_samples=100,
            return_sites=["w0", "ws", "w", "mu", "sigma"],
        )(None)
        loss_list = model.loss_list
    else:
        w_mean = torch.tensor([w_mean]).to(device)
        w_sigma = torch.tensor([w_sigma]).to(device)
        model_matrix = torch.tensor(features_matrix).float().to(device)
        data = torch.tensor(data_matrix).float().to(device)
        if modelchoice == "linear_softplus_log":
            model = LinearRegressionVarSoftplusLog(
                model_matrix,
                n_genes,
                w_mean,
                w_sigma,
                linear_softplus_coeffs["softplus_k"],
                linear_softplus_coeffs["softplus_beta"],
                linear_softplus_coeffs["softplus_offset"],
            )
        elif modelchoice == "linear_softplus":
            model = LinearRegressionVarSoftplus(
                model_matrix,
                n_genes,
                w_mean,
                w_sigma,
                linear_softplus_coeffs["softplus_k"],
                linear_softplus_coeffs["softplus_beta"],
                linear_softplus_coeffs["softplus_offset"],
            )
        elif modelchoice == "linear":
            model = LinearRegression(
                model_matrix, n_genes, w_mean, w_sigma, prior=prior
            )
        # https://pytorch.org/docs/master/generated/torch.optim.Adam.html#torch.optim.Adam
        adam_params = {"lr": 0.005}
        optimizer = Adam(adam_params)
        guide = AutoNormal(model)

        # stochastic variational inference
        svi = SVI(model, guide, optimizer, loss=Trace_ELBO(num_particles=5))

        # do gradient steps
        loss_list = []
        for step in range(n_steps):
            loss = svi.step(data)
            loss_list.append(loss)
        print("before predictive")
        pyro.set_rng_seed(42)
        trace = Predictive(
            model,
            guide=guide,
            num_samples=100,
            return_sites=["context_weights", "mu", "sigma"],
        )(
            None
        )  # None makes the model a generative model
        print("after predictive")
    return (trace, loss_list, model, guide)


if __name__ == "__main__":

    device = "cuda"  # cuda OR cpu

    parser = argparse.ArgumentParser(description="Run PLMCECS on selected data")

    parser.add_argument(
        "--lfcs",
        type=str,
        help="file containing LFCs ('Gene' column, other columns are cell lines)",
    )
    parser.add_argument(
        "--modelmat",
        type=str,
        help="file containing model matrix ('dummyID' column, other columns are contexts)",
    )
    parser.add_argument(
        "--modelchoice",
        type=str,
        default="linear_softplus_log",
        choices=(
            "linear",
            "linear_softplus_log",
        ),
        help="model to use",
    )

    parser.add_argument(
        "-mu",
        "--weight_mean",
        default=0,
        type=float,
        help="mean of normal distribution of context weight prior",
    )
    parser.add_argument(
        "-std",
        "--weight_std",
        type=float,
        help="standard deviation of normal distribution of context weight prior",
    )

    parser.add_argument(
        "-sp_coeffs",
        "--softplus_coeffs",
        type=str,
        help="file containing the coefficients for the softplus to fit the mean-standard deviation relationship",
    )
    parser.add_argument(
        "-prior",
        "--prior",
        type=str,
        default="normal",
        help="which prior to use for the weights",
    )
    parser.add_argument(
        "-nsteps",
        "--fitnsteps",
        type=int,
        default=20000,
        help="How many steps model should use to fit",
    )

    parser.add_argument(
        "--outputdir", type=str, help="Output directory for the results"
    )

    args = parser.parse_args()
    outputdir = args.outputdir

    # (mean of context_weights, std of context_weights)
    model_param = (args.weight_mean, args.weight_std)
    ###
    # DATA LOADING
    ###
    lfcs = pd.read_csv(args.lfcs)
    model_matrix = pd.read_csv(args.modelmat)
    if args.softplus_coeffs is not None:
        tmp = pd.read_csv(args.softplus_coeffs)
        linear_softplus_coeffs = {}
        linear_softplus_coeffs["softplus_k"] = tmp.loc[
            tmp.parameter == "softplus_k", "value"
        ].values[0]
        linear_softplus_coeffs["softplus_beta"] = tmp.loc[
            tmp.parameter == "softplus_beta", "value"
        ].values[0]
        linear_softplus_coeffs["softplus_offset"] = tmp.loc[
            tmp.parameter == "softplus_offset", "value"
        ].values[0]
    else:
        linear_softplus_coeffs = {
            "softplus_k": None,
            "softplus_beta": None,
            "softplus_offset": None,
        }

    ###
    # FIT MODEL
    ###
    # make sure essentiality values correspond to the same cell line order as in the feature matrix
    data = lfcs.loc[:, model_matrix.dummyID.values].values
    features_matrix = model_matrix.drop(columns="dummyID").values

    model_param = [float(i) for i in model_param]
    trace, loss_list, model, guide = run_model(
        device,
        data,
        features_matrix,
        w_mean=model_param[0],
        w_sigma=model_param[1],
        linear_softplus_coeffs=linear_softplus_coeffs,
        modelchoice=args.modelchoice,
        prior=args.prior,
        n_steps=args.fitnsteps,
    )
    # bring results back from gpu to cpu
    # convert the tensors into numpy arrays
    trace = {i: j.detach().cpu().numpy() for i, j in trace.items()}
    print("transferred to cpu")
    with h5py.File(outputdir + "trace.hdf5", "w") as f:
        for i, j in trace.items():
            f.create_dataset(i, data=j)

    fig, ax = plt.subplots(1, 2, figsize=(14, 7))
    # check if the model fit agrees with the input data
    rng = np.random.default_rng(seed=42)
    fit = rng.normal(
        loc=trace["mu"].mean(axis=0), scale=trace["sigma"].mean(axis=0)
    ).ravel()
    b_min = min(data.ravel().min(), fit.min())
    b_max = max(data.ravel().max(), fit.max())
    bins = np.linspace(b_min, b_max, num=1000)
    ax[0].hist(data.ravel(), bins=bins, histtype="step", label="data")
    ax[0].hist(fit, bins=bins, histtype="step", label="model")
    ax[0].axvline(0, color="grey")
    ax[0].set_xlabel("Essentiality scores", fontsize=fontsizes[1])
    ax[0].set_ylabel("Number of entries", fontsize=fontsizes[1])
    ax[0].tick_params(axis="both", which="major", labelsize=fontsizes[2])
    ax[0].legend(fontsize=fontsizes[2])

    ax[1].hist(data.ravel(), bins=bins, histtype="step", label="data")
    ax[1].hist(fit, bins=bins, histtype="step", label="model")
    ax[0].axvline(0, color="grey")
    ax[1].set_xlabel("Essentiality scores\nzoomed", fontsize=fontsizes[1])
    ax[1].set_ylabel("Number of entries", fontsize=fontsizes[1])
    ax[1].tick_params(axis="both", which="major", labelsize=fontsizes[2])
    ax[1].legend(fontsize=fontsizes[2])
    ax[1].set_xlim(-0.5, 2)
    plt.tight_layout()
    fig.savefig(outputdir + "fit_data_model.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    if args.modelchoice != "linear_softplus_hierarchy":
        quants = np.array([0.025, 0.05, 0.5, 0.95, 0.975])
        cred_interv = guide.quantiles(quants)
        for i, j in cred_interv.items():
            cred_interv[i] = j.detach().cpu().numpy().astype(float)

        cred_interv["quantiles"] = quants.astype(float)
        with h5py.File(outputdir + "credibility_intervals.hdf5", "w") as f:
            for i, j in cred_interv.items():
                f.create_dataset(i, data=j)

        with h5py.File(outputdir + "guide_loc_scale.hdf5", "w") as f:
            f.create_dataset(
                "location",
                data=guide._get_loc_and_scale("context_weights")[0]
                .detach()
                .cpu()
                .numpy(),
            )
            f.create_dataset(
                "scale",
                data=guide._get_loc_and_scale("context_weights")[1]
                .detach()
                .cpu()
                .numpy(),
            )

    # save model to call Predictive later again if needed
    torch.save({"guide": guide, "model": model}, outputdir + "fitted_model.pt")

    with open(outputdir + "loss_list.txt", "w") as f:
        for loss in loss_list:
            f.write(str(loss) + "\n")

    fig, ax = plt.subplots(1, 1, figsize=(14, 7))
    ax.plot(loss_list)
    fig.savefig(outputdir + "loss_all.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    fig, ax = plt.subplots(1, 1, figsize=(14, 7))
    ax.plot(loss_list[-5000:])
    fig.savefig(outputdir + "loss_last5000.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    with open(outputdir + "README.txt", "w") as f:
        f.write("Model choice: {}\n".format(str(args.modelchoice)))
        f.write("Model parameters: {}\n".format(str(model_param)))
        f.write("Prior: {}\n".format(args.prior))
        f.write("Number of steps: {}\n".format(args.fitnsteps))
