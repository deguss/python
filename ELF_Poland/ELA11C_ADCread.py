import numpy as np


def _trim_tail_with_footer_guard(
    Bx: np.ndarray, By: np.ndarray, min_zero_run_before_footer: int = 5
) -> tuple[np.ndarray, np.ndarray]:
    """Trim trailing zero-padding samples, including a single isolated non-zero
    footer sample that appears immediately after a run of trailing zeros.
    """
    n = len(Bx)
    if n == 0:
        return Bx, By

    # Count contiguous (0, 0) samples at the very end
    end_zeros = 0
    i = n - 1
    while i >= 0 and Bx[i] == 0 and By[i] == 0:
        end_zeros += 1
        i -= 1

    if end_zeros > 0:
        cut = n - end_zeros
        return Bx[:cut], By[:cut]

    # If the final sample is non-zero, check whether it is preceded by a zero-padding run
    if n >= 2:
        j = n - 2
        zero_run = 0
        while j >= 0 and Bx[j] == 0 and By[j] == 0:
            zero_run += 1
            j -= 1
        if zero_run >= min_zero_run_before_footer:
            cut = j + 1
            return Bx[:cut], By[:cut]

    # Fallback: trim any trailing samples where both channels are zero
    both_nonzero = np.where((Bx != 0) | (By != 0))[0]
    if len(both_nonzero) > 0:
        last_idx = int(both_nonzero[-1])
        return Bx[: last_idx + 1], By[: last_idx + 1]

    return np.array([], dtype=Bx.dtype), np.array([], dtype=By.dtype)


def ela11c_adc_read(fn):
    # A teljes fájl beolvasása előjel nélküli 8-bites egész számokként
    raw = np.fromfile(fn, dtype=np.uint8)

    if len(raw) < 64:
        print("Number of samples 0 (fs=3kHz)")
        return np.array([], dtype=np.int32), np.array([], dtype=np.int32), 0, 0.0

    header = raw[:64]

    # MATLAB 1-alapú indexelése (49, 50) Pythonban 48 és 49
    first_sample = int(header[48]) * 256 + int(header[49])
    tini = first_sample / 1250e3 - 20e-6

    file_size = len(raw)
    chunks = []

    # 1. A 0. blokk feldolgozása (64-511. bájtok)
    # A 64-es indexű bájtot a MATLAB kód is átugorja, a 65-östől indul 89 minta (445 bájt)
    if file_size >= 65 + 89 * 5:
        chunk0 = raw[65 : 65 + 89 * 5].reshape(89, 5)
        chunks.append(chunk0)
    elif file_size > 65:
        avail_samples = (file_size - 65) // 5
        if avail_samples > 0:
            chunk0 = raw[65 : 65 + avail_samples * 5].reshape(avail_samples, 5)
            chunks.append(chunk0)

    # 2. A teljes, 512 bájtos adatblokkok feldolgozása (512. bájttól)
    offset = 512
    num_full_blocks = max(0, (file_size - offset) // 512)

    if num_full_blocks > 0:
        blocks = raw[offset : offset + num_full_blocks * 512].reshape(num_full_blocks, 512)
        # Minden blokk első 510 bájtja az adat (102 db 5 bájtos minta), a maradék 2 bájt padding
        data_bytes = blocks[:, :510].ravel()
        chunks.append(data_bytes.reshape(-1, 5))

    # 3. Maradék (részleges) blokk feldolgozása a fájl végén
    offset += num_full_blocks * 512
    remaining_bytes = file_size - offset
    if remaining_bytes >= 5:
        usable_bytes = min(remaining_bytes, 510)
        num_samples = usable_bytes // 5
        if num_samples > 0:
            partial_chunk = raw[offset : offset + num_samples * 5].reshape(num_samples, 5)
            chunks.append(partial_chunk)

    # Adatok rekonstrukciója vektorizált bitműveletekkel
    if len(chunks) > 0:
        all_chunks = np.vstack(chunks).astype(np.int32)

        # Shiftelés és maszkolás a MATLAB logika alapján
        Bx = (all_chunks[:, 0] >> 2) * 65536 + all_chunks[:, 1] * 256 + all_chunks[:, 2]
        By = (all_chunks[:, 0] & 3) * 65536 + all_chunks[:, 3] * 256 + all_chunks[:, 4]

        Bx, By = _trim_tail_with_footer_guard(Bx, By, min_zero_run_before_footer=5)
    else:
        Bx = np.array([], dtype=np.int32)
        By = np.array([], dtype=np.int32)

    nr = len(Bx)
    print(f"Number of samples {nr} (fs=3kHz)")

    return Bx, By, nr, tini
