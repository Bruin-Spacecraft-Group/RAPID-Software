"""
Driver module for the 1509T012B reaction wheel motor using the SC 1801 P speed controller
"""

import pwmio
import digitalio
import frequencyio


class ReactionWheel:
    """
    Reaction wheel class that includes speed controller
    """

    # SC 1801 P FG configured for a sensored BL motor: 3 pulses per revolution.
    FG_PULSES_PER_REVOLUTION = 3

    def __init__(self, unsoll, diro, fg):
        self.unsoll = pwmio.PWMOut(unsoll)
        # Digital In - Directional
        self.diro = digitalio.DigitalInOut(diro)
        self.diro.direction = digitalio.Direction.OUTPUT
        # Frequency output from the speed controller
        self.fg = frequencyio.FrequencyIn(fg)

    def get_speed(self) -> float:
        """
        Returns the duty cycle value of the motor (-2^16 to 2^16)

        Returns Positive if Clockwise, Negative if Counterclockwise
        """

        dire = 1 if self.get_direction() else -1

        return dire * self.unsoll.duty_cycle

    def get_speed_pc(self) -> float:
        """
        Returns the duty cycle value of the motor as a percentage (-100 to 100)

        Returns Positive if Clockwise, Negative if Counterclockwise
        """

        dire = 1 if self.get_direction() else -1

        return dire * (self.unsoll.duty_cycle / (2**16 - 1)) * 100

    def get_direction(self):
        """
        Returns motor direction

        Returns True if Clockwise, False if Anticlockwise
        """
        return self.diro.value

    def set_speed(self, dc: float):
        """
        Sets speed by duty cycle and direction
        Positive dc values are clockwise and Negative values anticlockwise

        :param dc: from domain [-2^16 to 2^16]
        """
        if dc >= 0:
            self.diro.value = True  # Clockwise
            self.unsoll.duty_cycle = dc
        elif dc < 0:
            self.diro.value = False  # counterclockwise
            self.unsoll.duty_cycle = dc

    def set_speed_pc(self, pc: int):
        """
        Sets speed by percentage and direction.
        Positive values clockwise, Negative values anticlockwise

        :param pc: from domain [-100 to 100]
        """
        maxs = 2**16 - 1

        self.set_speed((pc / 100) * maxs)

    def get_real_rpm(self) -> float:
        """
        Reads hall sensors to gauge the real speed the motor is spinning at in rpm

        Returns result in rpm
        """

        rpm = self.fg.value * 60 / self.FG_PULSES_PER_REVOLUTION
        return rpm if self.get_direction() else -rpm

    def get_expected_rpm(self, est_load) -> float:
        """
        Returns the expected inertial speed of the motor in rpm based on the duty cycle
        and estimated load (in milli N*m)

        Returns result in rpm
        """

        maxs = 2**16 - 1

        # no-load speed curve
        n0 = 14_900
        max_rpm = 40_000
        grad = 17_423 # gradient of linear curve

        n = max(0, min(n0 - grad*est_load, max_rpm)) # caps off between 0, 40,000

        return (self.unsoll.duty_cycle / maxs) * n
