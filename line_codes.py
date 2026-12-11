def encode_nrz_l(bits: list[bool]) -> list[tuple[int, int]]:
    wave = []
    for bit in bits:
        level = 1 if bit else -1
        wave.append((level, level))
    return wave

def decode_nrz_l(wave: list[tuple[int, int]]) -> list[bool]:
    return [first > 0 for first, second in wave]

def encode_mlt3(bits: list[bool]) -> list[tuple[int, int]]:
    cycle = [0, 1, 0, -1]
    position = 0
    wave = []
    for bit in bits:
        if bit:
            position = (position + 1) % len(cycle)
        level = cycle[position]
        wave.append((level, level))
    return wave

def decode_mlt3(wave: list[tuple[int, int]]) -> list[bool]:
    previous = 0  # Known level just before the first bit
    bits = []
    for first, second in wave:
        bits.append(first != previous)
        previous = second
    return bits

def encode_diff_manchester(bits: list[bool]) -> list[tuple[int, int]]:
    level = 1  # Known level just before the first bit
    wave = []
    for bit in bits:
        if not bit:
            level = -level  # Transition at the start of a zero
        first = level
        level = -level  # Mid-bit transition for every bit
        wave.append((first, level))
    return wave

def decode_diff_manchester(wave: list[tuple[int, int]]) -> list[bool]:
    previous = 1
    bits = []
    for first, second in wave:
        if first == second:
            raise ValueError("Missing Differential Manchester mid-bit transition")
        bits.append(first == previous)
        previous = second
    return bits

def test():
    bits = [False] * 4 + [True] * 4
    methods = [
        ("NRZ-L", encode_nrz_l, decode_nrz_l),
        ("MLT-3", encode_mlt3, decode_mlt3),
        ("Differential Manchester", encode_diff_manchester, decode_diff_manchester),
    ]

    for name, encode, decode in methods:
        wave = encode(bits)
        recovered = decode(wave)
        print(name, wave, "->", recovered)
        assert recovered == bits
