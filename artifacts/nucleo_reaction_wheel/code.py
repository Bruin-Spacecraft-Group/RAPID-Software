"""
Testing module for the reaction wheel and speed controller driver

This is a "dumb" test script for the nucleo h7 board
"""

import microcontroller as mc
import digitalio

import reaction_wheel as rw

print("code running")

# PA0 unsoll, PA1 dir, PA4 fg
sc = rw.ReactionWheel(mc.pin.PB00, mc.pin.PA01, mc.pin.PA00)

# Digital input "USER" button PC13
ub = digitalio.DigitalInOut(mc.pin.PC13)

print("successful init")

if __name__ == "__main__":
    speed = float(input("0-100: ")) # full speed 100
    print(speed, sc.get_speed())

    while True:
        sc.set_speed(int((speed/100)*2**16))

        # expected RPM at inertial speed (after acceleration)
        e0 = sc.get_expected_rpm(0)

        # RPM from frequencyio
        r = sc.get_real_rpm()
        print(f"expected RPM: {e0} \nreal RPM: {r}")
