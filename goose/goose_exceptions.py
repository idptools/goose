
class GooseException(Exception):
    pass

class GooseError(Exception):
    pass

class GooseInputError(Exception):
    pass

class GooseFail(Exception):
    pass

class GooseKappaFail(GooseFail):
    pass

class GooseInstallError(Exception):
    pass

class GooseBackendBug(Exception):
    pass