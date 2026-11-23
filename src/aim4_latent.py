import numpy as np
import torch
import torch.nn as nn
from torch.utils.data import DataLoader, TensorDataset
from src.config import RANDOM_STATE, MODELS_DIR, FIGURES_DIR


class Autoencoder(nn.Module):
    """Feedforward autoencoder for Olink NPX protein expression data."""

    def __init__(self, input_dim: int, latent_dim: int = 16):
        """Args:
            input_dim: Number of protein features.
            latent_dim: Bottleneck dimension.
        """
        super().__init__()
        self.encoder = nn.Sequential(
            nn.Linear(input_dim, 512), nn.ReLU(),
            nn.Linear(512, 128),       nn.ReLU(),
            nn.Linear(128, latent_dim),
        )
        self.decoder = nn.Sequential(
            nn.Linear(latent_dim, 128), nn.ReLU(),
            nn.Linear(128, 512),        nn.ReLU(),
            nn.Linear(512, input_dim),
        )

    def forward(self, x: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        """Returns (reconstruction, latent_vector)."""
        z = self.encoder(x)
        return self.decoder(z), z


class VAE(nn.Module):
    """Variational Autoencoder for Olink NPX protein expression data."""

    def __init__(self, input_dim: int, latent_dim: int = 16):
        """Args:
            input_dim: Number of protein features.
            latent_dim: Latent space dimension.
        """
        super().__init__()
        self.encoder = nn.Sequential(
            nn.Linear(input_dim, 512), nn.ReLU(),
            nn.Linear(512, 128),       nn.ReLU(),
        )
        self.fc_mu     = nn.Linear(128, latent_dim)
        self.fc_logvar = nn.Linear(128, latent_dim)
        self.decoder = nn.Sequential(
            nn.Linear(latent_dim, 128), nn.ReLU(),
            nn.Linear(128, 512),        nn.ReLU(),
            nn.Linear(512, input_dim),
        )

    def reparameterise(self, mu: torch.Tensor, logvar: torch.Tensor) -> torch.Tensor:
        """Reparameterisation trick: z = mu + eps * std."""
        std = torch.exp(0.5 * logvar)
        eps = torch.randn_like(std)
        return mu + eps * std

    def forward(self, x: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """Returns (reconstruction, mu, logvar)."""
        h   = self.encoder(x)
        mu  = self.fc_mu(h)
        lv  = self.fc_logvar(h)
        z   = self.reparameterise(mu, lv)
        return self.decoder(z), mu, lv


def train_autoencoder(
    X: np.ndarray, latent_dim: int = 16, epochs: int = 50,
    batch_size: int = 512, lr: float = 1e-3
) -> tuple[Autoencoder, np.ndarray]:
    """Train standard autoencoder on protein matrix.

    Args:
        X: (n_samples, n_proteins) numpy array, already QC-passed and scaled.
        latent_dim: Bottleneck dimension.
        epochs: Training epochs.
        batch_size: Mini-batch size.
        lr: Learning rate.

    Returns:
        (model, latent_embeddings) where latent_embeddings has shape (n_samples, latent_dim).
    """
    torch.manual_seed(RANDOM_STATE)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Training autoencoder on {device}")

    X_t     = torch.FloatTensor(X).to(device)
    loader  = DataLoader(TensorDataset(X_t), batch_size=batch_size, shuffle=True)

    model = Autoencoder(input_dim=X.shape[1], latent_dim=latent_dim).to(device)
    opt   = torch.optim.Adam(model.parameters(), lr=lr)
    crit  = nn.MSELoss()

    for epoch in range(epochs):
        model.train()
        total = 0.0
        for (batch,) in loader:
            recon, _ = model(batch)
            loss = crit(recon, batch)
            opt.zero_grad()
            loss.backward()
            opt.step()
            total += loss.item()
        if (epoch + 1) % 10 == 0:
            print(f"Epoch {epoch+1}/{epochs} | MSE Loss: {total/len(loader):.4f}")

    torch.save(model.state_dict(), MODELS_DIR / "autoencoder.pt")

    model.eval()
    with torch.no_grad():
        _, Z = model(X_t)
    return model, Z.cpu().numpy()


def train_vae(
    X: np.ndarray, latent_dim: int = 16, epochs: int = 50,
    batch_size: int = 512, lr: float = 1e-3, beta: float = 1.0
) -> tuple[VAE, np.ndarray]:
    """Train Variational Autoencoder on protein matrix.

    Args:
        X: (n_samples, n_proteins) numpy array.
        latent_dim: Latent space dimension.
        epochs: Training epochs.
        batch_size: Mini-batch size.
        lr: Learning rate.
        beta: Weight on KL divergence term (beta-VAE; use 1.0 for standard VAE).

    Returns:
        (model, latent_mu) where latent_mu is the mean embeddings (n_samples, latent_dim).
    """
    torch.manual_seed(RANDOM_STATE)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Training VAE on {device}")

    X_t    = torch.FloatTensor(X).to(device)
    loader = DataLoader(TensorDataset(X_t), batch_size=batch_size, shuffle=True)

    model = VAE(input_dim=X.shape[1], latent_dim=latent_dim).to(device)
    opt   = torch.optim.Adam(model.parameters(), lr=lr)

    for epoch in range(epochs):
        model.train()
        total = 0.0
        for (batch,) in loader:
            recon, mu, lv = model(batch)
            recon_loss = nn.functional.mse_loss(recon, batch, reduction="sum")
            kl_loss    = -0.5 * torch.sum(1 + lv - mu.pow(2) - lv.exp())
            loss = recon_loss + beta * kl_loss
            opt.zero_grad()
            loss.backward()
            opt.step()
            total += loss.item()
        if (epoch + 1) % 10 == 0:
            print(f"Epoch {epoch+1}/{epochs} | ELBO Loss: {total/len(X):.4f}")

    torch.save(model.state_dict(), MODELS_DIR / "vae.pt")

    model.eval()
    with torch.no_grad():
        _, mu, _ = model(X_t)
    return model, mu.cpu().numpy()


def umap_embed(
    Z: np.ndarray, n_neighbors: int = 15, seed: int = RANDOM_STATE,
    low_memory: bool = True
) -> np.ndarray:
    """Run UMAP dimensionality reduction on latent embeddings.

    Args:
        Z: (n_samples, latent_dim) array.
        n_neighbors: UMAP n_neighbors parameter. Lower = less RAM.
        seed: Random seed.
        low_memory: Use forest-based kNN (slower but halves peak RAM).

    Returns:
        Z2d: (n_samples, 2) 2D UMAP projection.
    """
    import umap as umap_lib
    reducer = umap_lib.UMAP(
        n_components=2, random_state=seed,
        n_neighbors=n_neighbors, low_memory=low_memory,
    )
    return reducer.fit_transform(Z)


def clustering_metrics(Z: np.ndarray, cancer_labels_df, label_col: str) -> dict:
    """Compute silhouette score in latent space.

    Args:
        Z: (n_samples, d) embedding array.
        cancer_labels_df: DataFrame with cancer label columns aligned with Z rows.
        label_col: Which column to use as the cluster label (e.g. 'Prostate_Cancer').

    Returns:
        Dict with silhouette_score.
    """
    from sklearn.metrics import silhouette_score
    labels = cancer_labels_df[label_col].values
    if len(np.unique(labels)) < 2:
        return {"silhouette_score": np.nan}
    score = silhouette_score(Z, labels, sample_size=5000, random_state=RANDOM_STATE)
    return {"silhouette_score": float(score)}
