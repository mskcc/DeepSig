import numpy as np
import torch


def predict_scores(model_path, counts):
    """Return per-signature probabilities from a torch.export MLP model.

    model_path: .pt2 file (torch.export.save) whose module maps a (n, 96)
        count tensor to (n, n_signatures) probabilities.
    counts: (n, 96) array of trinucleotide counts.
    """
    # An exported program is loaded instead of unpickling a checkpoint, so no
    # arbitrary code is executed when the model file comes from the network.
    model = torch.export.load(model_path).module()
    x = torch.as_tensor(np.asarray(counts, dtype=np.float32))
    with torch.no_grad():
        probs = model(x)
    return probs.cpu().numpy().astype(np.float64)
