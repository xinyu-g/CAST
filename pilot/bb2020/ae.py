"""B&B 2020 autoencoder imputer, ported from external/ImputeDistances/Autoencoder.py (commit 0a5f5d4) to tf.keras 2.

Unchanged from the original: layer sizes (min(2000,8n), min(500,2n), ceil(n/2), n), ReLU hidden layers, sigmoid
output, dropout 0.75, no L1/L2 penalty, Adam with default settings, loss = MSE over observed cells,
missing cells start at -1 and are refilled after every epoch as x' = 0.25 x + 0.75 p, one full batch of all
rows (shuffled) per epoch, 10,000 epochs or observed MAE < 1e-6, output = mean of the (i, j) and (j, i) cells.
Changed: Keras 1 argument names; glorot_normal is spelled as the untruncated normal Keras 1 used; a seed;
arrays in and out instead of the GUI file dialog. No scaling is applied here (the original has none);
callers scale inputs into (0, 1) when their distances can reach 1.

Usage (bb2020 env): python ae.py in.npy out.npy [seed] [epochs]   (in.npy: n x n, NaN = missing)
"""
import sys, time
import numpy as np

def impute(D, seed=0, epochs=10000, recurrent_weight=0.75, dropout=0.75, verbose=False):
    import tensorflow as tf
    tf.keras.utils.set_random_seed(seed)
    data = np.array(D, dtype=np.float64)
    n = data.shape[1]
    missing = np.isnan(data)
    data[missing] = -1
    init = tf.keras.initializers.VarianceScaling(1.0, "fan_avg", "untruncated_normal", seed=seed)
    sizes = [min(2000, 8 * n), min(500, 2 * n), int(np.ceil(0.5 * n))]
    model = tf.keras.Sequential([tf.keras.Input(shape=(2 * n,))])
    for s in sizes:
        model.add(tf.keras.layers.Dense(s, activation="relu", kernel_initializer=init))
        model.add(tf.keras.layers.Dropout(dropout))
    model.add(tf.keras.layers.Dense(n, activation="sigmoid", kernel_initializer=init))

    def loss(input_and_mask, y_pred):
        x, m = input_and_mask[:, :n], input_and_mask[:, n:]
        obs = 1 - m
        return tf.keras.losses.mse(x * obs, y_pred * obs)

    model.compile(optimizer="adam", loss=loss)
    mask_f = missing.astype(np.float64)
    observed = ~missing
    rng = np.random.default_rng(seed)
    for epoch in range(epochs):
        inp = np.hstack([data, mask_f]).astype(np.float32)
        idx = rng.permutation(len(inp))
        model.train_on_batch(inp[idx], inp[idx])  # batch_size = n: one batch per epoch
        pred = model(inp, training=False).numpy().astype(np.float64)
        mae = np.mean(np.abs(data[observed] - pred[observed]))
        if verbose and epoch % 500 == 0:
            print("epoch", epoch, "observed mae", mae, flush=True)
        data[missing] *= 1.0 - recurrent_weight
        data[missing] += recurrent_weight * pred[missing]
        if mae < 1e-6:
            break
    out = np.array(D, dtype=np.float64)
    sym = (data + data.T) / 2
    out[missing] = sym[missing]
    return out, epoch + 1

if __name__ == "__main__":
    D = np.load(sys.argv[1])
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    epochs = int(sys.argv[4]) if len(sys.argv) > 4 else 10000
    t0 = time.time()
    out, ran = impute(D, seed=seed, epochs=epochs, verbose=True)
    np.save(sys.argv[2], out)
    print("AE_DONE epochs", ran, "seconds", round(time.time() - t0, 1))
