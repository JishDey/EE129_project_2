import random
rng = random.Random(742)
bits_list = [rng.getrandbits(1) for _ in range(6)]
print(bits_list)  # e.g., [1, 0, 1, 1, 0, 0, 1, 0]

def make_nrzl(bits):
    nrzl_signal = []
    time = 0
    bit_index = 0
    while(bit_index < len(bits)):
        nrzl_signal.append([time,1] if bits_list[bit_index] == 1 else [time,-1])
        time+=1/16
        if(time % 1 == 0):
            bit_index += 1
    return nrzl_signal

def make_diffmanch(bits):
    diffmanch_signal = []
    time = 0
    prev_signal = 1
    signal = 0
    bit_index = 0
    while (bit_index < len(bits)):
        if (time%(1/2) == 0): #If time is integer or half val change
            signal = -prev_signal
        if (time%(1) == 0): #If time is integer override depending on bit val
            if bits_list[bit_index] == 1:
                signal = prev_signal
            else:
                signal = -prev_signal
        diffmanch_signal.append([time,signal])
        time+=1/16
        prev_signal = signal
        if(time % 1 == 0):
            bit_index += 1
    return diffmanch_signal

def dc_mean(bits):
    accumulated_value = 0
    for bit in bits:
        accumulated_value += bit[0]
    return accumulated_value/len(bits)

def normalize_average_power(R, bits):
    accumulated_value = 0
    for bit in bits:
        accumulated_value += (bit[0] ** 2)/R
    return accumulated_value / (len(bits) / 16)

diffmanch_signal = make_diffmanch(bits_list)
print(dc_mean(diffmanch_signal))
print(normalize_average_power(1,diffmanch_signal))
